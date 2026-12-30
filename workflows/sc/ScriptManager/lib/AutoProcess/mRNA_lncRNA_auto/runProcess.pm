package runProcess;

use strict;
use warnings;
use ScriptManager;
use Exporter;
use Carp qw(confess);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads ('exit' => 'threads_only');
use threads::shared;
use Thread::Queue;
use POSIX;

use lib dirname(__FILE__);
use checkConfig;
use modules;
use Command_or_log;

our @ISA = qw(Exporter); 
our @EXPORT = qw(runProcess createAnalysisModules);
our @EXPORT_OK = qw(runProcess createAnalysisModules);

# blast db path is written in script.json
my %blast_db=(
	NR => {
		plant  => $PATH_IN_ENV->{'nr_plant'},
		animal => $PATH_IN_ENV->{'nr_animal'},
		fungi  => $PATH_IN_ENV->{'nr_fungi'},
	},
	eggNOG => {
		plant  => $PATH_IN_ENV->{'eggNOG_plant'},
		animal => $PATH_IN_ENV->{'eggNOG_animal'},
		fungi  => $PATH_IN_ENV->{'eggNOG_fungi'},
	},
	swissprot => $PATH_IN_ENV->{'swissprot'}
);
my %diamond_db=(
	NR => {
		plant  => $PATH_IN_ENV->{'diamond_nr_plant'},
		animal => $PATH_IN_ENV->{'diamond_nr_animal'},
		fungi  => $PATH_IN_ENV->{'diamond_nr_fungi'},
	},
	eggNOG => {
		plant  => $PATH_IN_ENV->{'diamond_eggNOG_plant'},
		animal => $PATH_IN_ENV->{'diamond_eggNOG_animal'},
		fungi  => $PATH_IN_ENV->{'diamond_eggNOG_fungi'},
	},
	KEGG => {
		plant  => $PATH_IN_ENV->{'diamond_kegg_plant'},
		animal => $PATH_IN_ENV->{'diamond_kegg_animal'},
		fungi  => $PATH_IN_ENV->{'diamond_kegg_fungi'},
	},
	GO => {
		plant  => $PATH_IN_ENV->{'diamond_eggNOG_mapper2GO_plant'},
		animal => $PATH_IN_ENV->{'diamond_eggNOG_mapper2GO_animal'},
		fungi  => $PATH_IN_ENV->{'diamond_eggNOG_mapper2GO_fungi'},
	},
	swissprot => $PATH_IN_ENV->{'diamond_swissprot'}
);

my $outDir = "";
my $cfgDir = "";
my $cmdOut;
my %cfg;
my %ref;
my @samples;
my @mRNAContrast;
my @lncRNAContrast;
my $logDir;
my $log;

# same shared variables in all threads.
my $q = Thread::Queue->new();
my %completed : shared = ();
my %failed : shared = ();
my %prerequisiteFailed : shared = ();
my %inQueue : shared = ();
my @readyForRun; # used for no parallel
my %analysisModules = %{ createAnalysisModules(
	outDir => $outDir,
	cfgDir => $cfgDir,
	cfg => \%cfg,
	ref => \%ref,
	samples => \@samples,
	mRNAContrast => \@mRNAContrast,
	lncRNAContrast => \@lncRNAContrast
) };

sub runProcess{
	my %opt = @_;

	my $BEGIN_TIME=time();
	$outDir = $opt{'outDir'};
	$cfgDir = $opt{'cfgDir'};
	$cmdOut = $opt{'cmdOut'};
	$logDir = "$outDir/LOG/".GetTime();
	$log= $cmdOut ? "" : "$logDir/run.log";

	mkdir $outDir unless -d $outDir || $cmdOut;
	mkdir "$outDir/LOG" unless -d "$outDir/LOG" || $cmdOut;
	mkdir $logDir unless -d $logDir || $cmdOut;
	unlink $cmdOut if $cmdOut;

	initLog($log);
	setLogMDC(module => "ProcessStart"); #action => "Run", 
	INFO("---------------------------------------------------------------");
	INFO("$0 program start.");
	INFO("---------------------------------------------------------------");

	setLogMDC(module => "CheckConfig");
	#check config
	my %global = checkConfig(%opt, analysisModules=> \%analysisModules, skipCheckFiles => $cmdOut);
	%cfg = %{$global{"cfg"}};
	%ref = %{$global{"ref"}};
	@samples = @{$global{"samples"}} if $global{"samples"};
	@mRNAContrast = @{$global{"mRNAContrast"}} if $global{"mRNAContrast"};
	@lncRNAContrast = @{$global{"lncRNAContrast"}} if $global{"lncRNAContrast"};

	# after all value in config are gotten, create analysis modules again.
	%analysisModules = %{ createAnalysisModules(
		outDir => $outDir,
		cfgDir => $cfgDir,
		cfg => \%cfg,
		ref => \%ref,
		samples => \@samples,
		mRNAContrast => \@mRNAContrast,
		lncRNAContrast => \@lncRNAContrast
	) };
	initPriority(); # add initial priority to %analysisModules from $Bin/amPriority.ini
	checkReadyForRun();

	if($cmdOut || $cfg{"Global"}{"noParallel"}){
		while(my $am = shift @readyForRun){ 
			runModule($am);
		} 
	}else{
		# create specified number threads and run analysisModules in queue
		my @threads;
		foreach my $i (1..$cfg{"ModuleParam"}{"analysisModulesThread"}) { 
			push @threads, threads->create( sub { 
				while(my $am = $q->dequeue()) { 
					runModule($am);
				}
			});
		} 
		map { $_->join() } @threads; #block the queue until all threads in %threads done	
	}

	report() if !$cmdOut;

	setLogMDC(module => "ProcessEnd");
	print STDOUT "\nDone. Total time : ", time()-$BEGIN_TIME, "s\n";
	INFO("---------------------------------------------------------------");
	INFO("Done. Total time : ".(time()-$BEGIN_TIME)."s");
	INFO("---------------------------------------------------------------\n\n");
}

sub addDefaultOpts{
	my %opt = @_;
	my %opts = %{ $opt{"opts"} };

	# if submitAll is defined, all analysismodules submit should be the same as $cfg{"Global"}{"submitAll"},
	# else the default value defined in its run subroutine
	my $opt = { 
		item_id=>$cfg{"Global"}{"item_id"}, 
		runLog => $log,
		checkLog => "$logDir/check.log",
		cmdOut => $cmdOut,
		shScriptPrefix => $opt{"analysisModule"},
		shScriptDir => "$logDir/quick_qsub",
		submit => $cfg{"Global"}{"submitAll"}
	};

	map { $opt->{$_} = $opts{$_} } keys %opts;

	return $opt;
}

sub checkReadyForRun{
	my $uncompleted = 0;

	foreach my $am (keys %analysisModules){
		# check the analysisModules selected in config.ini but not completed or failed or prerequisiteFailed, and also not inQueue
		if($cfg{"AnalysisModules"}{$am}){
			 if(!$completed{$am} && !$inQueue{$am} && !$failed{$am} && !$prerequisiteFailed{$am}){
				# two conditions for analysisModule to run:
				# 1. no prerequisite
				# 2. no prerequisites that are selected in config.ini but not completed
				if( ! $analysisModules{$am}{"prerequisite"} || 
					! grep { $cfg{"AnalysisModules"}{$_} && !$completed{$_} } @{$analysisModules{$am}{"prerequisite"}}){
					# it seems no matter if there are analysismodule in the queue, $q->insert will add new items to the queue
					# without exception. If there is no analysismodule in the queue, $q->insert will add new items to the head
					# of the queue
					if($cmdOut || $cfg{"Global"}{"noParallel"}){
						if(@readyForRun){
							my $index; 
							foreach my $i (0..$#readyForRun){
								if(calPriority($am) > calPriority($readyForRun[$i])){
									$index = $i;
									last;
								}
							}
							! defined $index ? push @readyForRun, $am : 
								$index ==0 ? unshift @readyForRun, $am :
								(@readyForRun = ( @readyForRun[0..$index-1], $am, @readyForRun[$index..$#readyForRun] ) ); 
						}else{
							push @readyForRun, $am;
						}
					}else{
						# if the priority is lower than any one in the queue, add it to the end of the queue, otherwise insert it
						# before all analysismodule with priority lower than it
						if($q->pending()){
							my $index;
							foreach my $i (0..$q->pending()-1){
								if(calPriority($am) > calPriority($q->peek($i))){
									$index = $i;
									last;
								}
							}
							defined $index ? $q->insert($index, $am) : $q->enqueue($am); 
						}else{
							$q->enqueue($am);
						}
					}

					$inQueue{$am} = 1;
				}
			}
			# if the selected analysisModules is not $completed or in queue, judge it as uncompleted
			$uncompleted++ if (!$completed{$am} && !$failed{$am} && !$prerequisiteFailed{$am}) || $inQueue{$am};
		}
	}

	# if there is no uncompleted analysisModule, end the queue
	$q->end() unless ($cmdOut || $cfg{"Global"}{"noParallel"}) || $uncompleted;
}

# calculate the current priority of analysis module
# rule: the priority of analysis module itself plus priority of all downstream analysis module
sub calPriority{
	my $am = $_[0];

	my @allPriority = calDownStreamAmPriority($am, $analysisModules{$am}{"priority"});
	my $priority = $analysisModules{$am}{"priority"};
	map { $priority = $priority > $_ ? $priority : $_ } @allPriority;

	return $priority;
}

sub calDownStreamAmPriority{
	my $targetAm = $_[0];
	my $priority = $_[1];

	my @priority;
	foreach my $am (keys %analysisModules){
		if($cfg{"AnalysisModules"}{$am} && !$completed{$am} && !$inQueue{$am} && !$failed{$am} && !$prerequisiteFailed{$am}){
			if(grep { $_ eq $targetAm } @{$analysisModules{$am}{"prerequisite"}}){
				# if the analysis module have downstream analysis module, recursively calculate
				# the sum of all down stream analysis module's priority , until reach the end of the chain
				my @return = calDownStreamAmPriority($am, $priority+$analysisModules{$am}{"priority"});
				if(@return){
					@priority = (@priority, @return);
				}else{
					push @priority, $priority+$analysisModules{$am}{"priority"};
				}
			}
		}
	}
	return @priority;
}

# record run time into 
sub collectRunTime{
	return if $cmdOut;
	my $am = $_[0];
	my $runTime = $_[1];

	my $hour = floor($runTime/3600);
	my $minute = floor( ($runTime - $hour*3600)/60 );
	my $second = $runTime - $hour*3600 - $minute*60;
	my $fmtTime = sprintf "%d:%02d:%02d", $hour, $minute, $second;

	open LOG, ">>$logDir/runTime.log";
	print LOG "$am\t$fmtTime\n";
	close LOG;
}

# get all downstream analysis modules of a specified analysis module
sub getDownStreamAm{
	my $targetAm = $_[0];
	#my $depth = $_[1] || 1;

	my @downstream;
	foreach my $am (keys %analysisModules){
		if($cfg{"AnalysisModules"}{$am} && !$completed{$am} && !$inQueue{$am}){
			if(grep { $_ eq $targetAm } @{$analysisModules{$am}{"prerequisite"}}){
				push @downstream, $am;
				@downstream= (@downstream, getDownStreamAm($am) );
			}
		}
	}
	return @downstream;
}

# read priority of all analysis modules from $Bin/amPriority.ini
# and add priority to %analysisModules
# putting the priority in $Bin/amPriority.ini instead of this script 
# is for data collecter to update priority value
sub initPriority{
	my %priority = %{ read_ini("$Bin/amPriority.ini") };
	%priority = %{$priority{""}};
	foreach my $am (keys %analysisModules){
		$analysisModules{$am}{"priority"} = $priority{$am};
	}
}

sub runModule{
	my $am = $_[0];

	# the log format is like [Y-M-D H:M:S][MDC][INFO] message
	# setLogMDC is to set the MDC part, see log4perl in cpan for details 
	setLogMDC(module => $am);
	INFO( "$am begins.");

	my $runTime;
	eval { 
		confess "No such analysisModule $am!" if !$analysisModules{$am};
		my $startTime = time();
		callModuleMethod(
			$analysisModules{$am}{"category"}, 
			$analysisModules{$am}{"module"} || $am, 
			"run",
			addDefaultOpts( analysisModule => $am, opts=>$analysisModules{$am}{"opts"}()), 
			$analysisModules{$am}{"argv"} ? $analysisModules{$am}{"argv"}() : []
		);
		$runTime = 	time() - $startTime;
	};

	if($cfg{"check"}{$am} && !$cmdOut){
		INFO( "checking $am result index.");

		eval {
			callModuleMethod(
				$analysisModules{$am}{"category"}, 
				$analysisModules{$am}{"module"} || $am, 
				"check",
				addDefaultOpts( analysisModule => $am, opts=>$analysisModules{$am}{"opts"}()), 
				$analysisModules{$am}{"argv"} ? $analysisModules{$am}{"argv"}() : []
			);
		};

		if($@){
			ERROR($@);
			exit(1);
		}

		INFO( "check $am result index done.");
	}

	# lock %completed, %failed, %prerequisiteFailed and %inQueue, otherwise the threads will conflict when changing them
	lock(%completed);
	lock(%failed);
	lock(%prerequisiteFailed);
	lock(%inQueue);

	if($@){
		ERROR($@);
		$failed{$am} = 1;
		map { $prerequisiteFailed{$_}=1 } (getDownStreamAm($am));
	}else{
		$completed{$am} = 1;
		collectRunTime($am, $runTime);
	}
	delete $inQueue{$am};
	checkReadyForRun();

	INFO( "$am done.");
	INFO("completed analysisModules: ".join(", ", keys %completed));
	INFO("failed analysisModules: ".join(", ", keys %failed));
	INFO("prerequisiteFailed analysisModules: ".join(", ", keys %prerequisiteFailed));
	INFO("analysisModules in queue(running and waiting): ".join(", ", keys %inQueue));
	INFO("uncompleted analysisModules: ".join(", ", 
		grep { $cfg{"AnalysisModules"}{$_} && !$completed{$_} && !$inQueue{$_} && !$failed{$_} && !$prerequisiteFailed{$_} } keys %analysisModules)
	);

}

# %analysisModules should be created twice, one for requiredItem check in checkConfig,
# one for initial all opts and argv after get config value. The opts and argv of an analysisModule 
# should be a subroutine, because perl will warn like "Use of uninitialized value in string eq" for 
# @samples, @mRNAContrast and @lncRNAContrast are empty at the beginning of run.
# priority rule: the approximate runtime of analysis module, unit hour
sub createAnalysisModules {
	my %opt = @_;

	my $outDir = $opt{"outDir"};
	my $cfgDir = $opt{"cfgDir"};
	my %cfg = %{ $opt{"cfg"} };
	my %ref = %{ $opt{"ref"} };
	my @samples = @{ $opt{"samples"} };
	my @mRNAContrast = @{ $opt{"mRNAContrast"} };
	my @lncRNAContrast = @{ $opt{"lncRNAContrast"} };

	return {
		rawDataFilter => {
			category =>"Base", 
			requiredItem => ["samples"],
			opts => sub {
				return { 
					raw=> "$cfgDir/raw_fastq.txt", 
					clean => $cfg{'ModuleParam'}{'rawbases'},
					t => $cfg{'ModuleParam'}{'rawDataFilterThread'},
					o=> "$outDir/02_Filter" 
				}
			}
		},

		hisat2 => {
			prerequisite => ["rawDataFilter"],
			category => "Base", 
			requiredItem => ["samples"],
			opts=> sub {
				return 	{
					x=> $ref{'DNA'}, 
					ss => $ref{'hisat2SS'},
					str_spec => $cfg{"ModuleParam"}{"str_spec"},
					o=> "$outDir/03_Map" 
				}
			}, 
			argv => sub {
				return [ map {"$_:$outDir/02_Filter/Clean_cutData/$_\_clean_R1.fq.gz,$outDir/02_Filter/Clean_cutData/$_\_clean_R2.fq.gz"} @samples ] 
			}
		},

		FastQC => { 
			prerequisite => ["rawDataFilter"],
			category => "Base", 
			requiredItem => ["samples"],
			opts => sub { return {o=> "$outDir/02_Filter/FastQC"} } ,
			argv => sub {
				return [ (map { "$outDir/02_Filter/Raw_Data/$_\_R1.fastq.gz" } @samples ), # if there is no (), the first map will treat the second map as the input array
						(map { "$outDir/02_Filter/Raw_Data/$_\_R2.fastq.gz" } @samples) ] 
			} 
		},

		innerDistance => { 
			prerequisite => ["hisat2"],
			category => "MapQC", 
			requiredItem => ["samples"],
			opts => sub { return {r=> $ref{'GTFbed'}, o=> "$outDir/04_MapQC/innerDistance"} },
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.bam"} @samples ] }
		},

		geneBodyCoverage => {
			prerequisite => ["hisat2"],
			category => "MapQC", 
			requiredItem => ["samples"],
			opts => sub { return { r=> $ref{'GTFbed'}, o=> "$outDir/04_MapQC/geneBody_coverage"} },
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.bam"} @samples ] }
		},

		readDistribution => { 
			prerequisite => ["hisat2"],
			category => "MapQC", 
			requiredItem => ["samples"],
			opts => sub { return { r=> $ref{'GTFbed'}, o=> "$outDir/04_MapQC/read_distribution"} },
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.bam"} @samples ] }
		},

		saturation => { 
			prerequisite => ["hisat2"],
			category => "MapQC", 
			requiredItem => ["samples"],
			opts => sub { return { r=> $ref{'GTFbed'}, o=> "$outDir/04_MapQC/RPKM_saturation" } },
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.bam"} @samples ] }
		},		

		mappedReadsDepth => { 
			prerequisite => ["hisat2"],
			category => "MapQC", 
			requiredItem => ["samples"],
			opts => sub { return { o=>"$outDir/04_MapQC/mappedReadsDepth",c=>$ref{'chr_list'}} },
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.bam"} @samples ] }
		},			

		mapStat => { 
			prerequisite => ["hisat2"],
			category => "MapQC", 
			requiredItem => ["samples"],
			opts => sub { return { gtf=>$ref{'GTF'}, o=>"$outDir/04_MapQC/map_stat" } },
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.bam"} @samples ] }
		},	

		mRNAExpression =>{
			prerequisite => ["hisat2"],
			category => "Expression", 
			requiredItem => ["samples"],
			opts => sub { 
				return { 
					gtf => $ref{"GTF"},
					a => $ref{"Annotation"},
					str_spec => $cfg{"ModuleParam"}{"str_spec"},
					o =>  "$outDir/05_Expression"
				}
			},
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.sortedByName.bam"} @samples ] }
		},

		mRNA_violin => { 
			prerequisite => ["mRNAExpression"],
			category => "Expression", 
			module => "violin", 
			opts => sub { return { fpkm => "$outDir/05_Expression/fpkm", o => "$outDir/05_Expression/picture"} }
		},

		mRNA_density => { 
			prerequisite => ["mRNAExpression"],
			category => "Expression", 
			module => "density", 
			opts => sub { return { fpkm => "$outDir/05_Expression/fpkm", o => "$outDir/05_Expression/picture"} }
		},

		mRNA_correlation => { 
			prerequisite => ["mRNAExpression"],
			category => "Expression", 
			module => "correlation", 
			opts => sub { return { fpkm => "$outDir/05_Expression/fpkm", o => "$outDir/05_Expression/picture"} }
		},

		mRNA_PCA => {
			prerequisite => ["mRNAExpression"],
			category => "Expression", 
			module => "PCA",
			requiredItem => ["mRNAGroup"],
			opts => sub { return {  r => "$outDir/05_Expression/read_count", g=> "$cfgDir/mRNA_group.txt", o => "$outDir/05_Expression/picture"} }
		},

		mRNA_upsetForExpGeneInSamples => { 
			prerequisite => ["mRNAExpression"],
			category => "Expression", 
			module => "upsetForExpGeneInSamples", 
			opts => sub { return { fpkm => "$outDir/05_Expression/fpkm", o => "$outDir/05_Expression/picture"} }
		},

		geneBiotypeStat => { 
			prerequisite => ["mRNAExpression"],
			category => "Expression", 
			opts => sub { return { gtf => $ref{"GTF"}, o => "$outDir/05_Expression"} },
			argv => sub { return [ map { "$_:$outDir/05_Expression/$_.read_count" } @samples ] }
		},

		mRNA_geneNumOfExpLevel => { 
			prerequisite => ["mRNAExpression"],
			category => "Expression",
			module => "geneNumOfExpLevel",  
			opts => sub { return { fpkm => "$outDir/05_Expression/fpkm", o => "$outDir/05_Expression/picture"} }
		},

		fpkmSaturation => { 
			prerequisite => ["hisat2"],
			category => "Expression", 
			requiredItem => ["samples"],
			opts => sub { return { gtf => $ref{'GTF'},  s => $cfg{"ModuleParam"}{"str_spec"}, o => "$outDir/05_Expression/fpkmSaturation" } },
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.sortedByName.bam" } @samples ] }
		},	

		mRNAGSEA => {
			prerequisite => ["mRNAExpression"],
			category => "DE", 
			requiredItem => ["mRNAGroup", "mRNAContrast"], 
			opts => sub { 
				return {
					i => "$outDir/05_Expression/fpkm",
					g => "$cfgDir/mRNA_group.txt",
					c => "$cfgDir/mRNA_contrast.txt",
					a => $ref{"Annotation"},
					org => $cfg{"ModuleParam"}{"enrichmentOrg"},
					o =>  "$outDir/11_GSEA"
				}
			}
		},

		mRNADESeq => {
			prerequisite => ["mRNAExpression"],
			category => "DE", 
			requiredItem => ["mRNAGroup", "mRNAContrast"], 
			opts => sub { 
				return {
					 i => "$outDir/05_Expression/read_count",
					g => "$cfgDir/mRNA_group.txt",
					c => "$cfgDir/mRNA_contrast.txt",
					a => $ref{"Annotation"},
					log2fc => $cfg{"ModuleParam"}{"mRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"mRNAPval"},
					o =>  "$outDir/06_DEG"
				}
			}
		},

		mRNA_diffTF => {
			prerequisite => ["mRNADESeq"],
			category => "DE", 
			module=> "mRNA_diffTF",
			requiredItem => ["mRNAGroup", "mRNAContrast"],
			opts => sub { 
				return { 
					deseq_dir => "$outDir/06_DEG/DESeq", 
					l => $cfg{"ModuleParam"}{"mRNALog2fc"}, 
					p => $cfg{"ModuleParam"}{"mRNAPval"}, 
					tf =>"$outDir/09_TFs/TF.detail.xls", 
					o => "$outDir/06_DEG/diffTF"
				}
			}
		},

		mRNA_heatmap => {
			prerequisite => ["mRNADESeq"],
			category => "DE", 
			module=> "heatmap",
			requiredItem => ["mRNAGroup", "mRNAContrast"],
			opts => sub { 
				return { 
					fpkm => "$outDir/05_Expression/fpkm", 
					g=>"$cfgDir/mRNA_group.txt", 
					log2fc => $cfg{"ModuleParam"}{"mRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"mRNAPval"}, 
					o => "$outDir/06_DEG/heatmap"
				}
			},
			argv => sub { return [ map {"$outDir/06_DEG/DESeq/read_count.$_->[0]_vs_$_->[1].DESeq.DE_results"} @mRNAContrast ] }
		},

		mRNA_trend => {
			prerequisite => ["mRNADESeq"],
			category => "DE", 
			module=> "trend",
			requiredItem => ["mRNAGroup", "mRNAContrast"],
			opts => sub { 
				return { 
					fpkm => "$outDir/05_Expression/fpkm", 
					g=>"$cfgDir/mRNA_group.txt", 
					log2fc => $cfg{"ModuleParam"}{"mRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"mRNAPval"}, 
					o => "$outDir/06_DEG/trend"
				}
			},
			argv => sub { return [ map {"$outDir/06_DEG/DESeq/read_count.$_->[0]_vs_$_->[1].DESeq.DE_results"} @mRNAContrast ] }
		},

		mRNA_venn => {
			prerequisite => ["mRNADESeq"],
			category => "DE", 
			module=> "venn",
			requiredItem => ["mRNAContrast"],
			opts => sub { 
				return { 
					log2fc => $cfg{"ModuleParam"}{"mRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"mRNAPval"}, 
					o => "$outDir/06_DEG/venn",
					a => $ref{"Annotation"}
				} 
			},
			argv => sub { return [ map {"$outDir/06_DEG/DESeq/read_count.$_->[0]_vs_$_->[1].DESeq.DE_results"} @mRNAContrast ] }
		},

		mRNA_V_MA => {
			prerequisite => ["mRNADESeq"],
			category => "DE", 
			module => "V_MA",
			requiredItem => ["mRNAContrast"],
			opts => sub { 
				return { 
					log2fc => $cfg{"ModuleParam"}{"mRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"mRNAPval"}, 
					o => "$outDir/06_DEG/V_MA" 
				}
			},
			argv => sub { return [ map {"$outDir/06_DEG/DESeq/read_count.$_->[0]_vs_$_->[1].DESeq.DE_results"} @mRNAContrast ] }
		},

		exonDEXSeq=>{
			prerequisite => ["mRNADESeq"],
			category => "DE", 
			requiredItem => ["samples", "mRNAGroup", "mRNAContrast"],
			opts => sub { 
				return { 
					group => "$cfgDir/mRNA_group.txt", 
					contrast => "$cfgDir/mRNA_contrast.txt",
					gff => $ref{"DEXSeq_gff"},
					str_spec => $cfg{"ModuleParam"}{"str_spec"},
					p => $cfg{"ModuleParam"}{"exonDEXSeqPval"}, 
					t => $cfg{"ModuleParam"}{"exonDEXSeqThread"}, 
					o => "$outDir/06_DEG/exonDEXSeq"
				}
			},
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.sortedByName.bam"} @samples ] }
		},

		mRNAGenomeCircos=>{
			prerequisite => ["mRNADESeq"],
			category => "DE", 
			module => "genomeCircos",
			requiredItem => ["mRNAContrast"],
			opts => sub { 
				return { 
					c => $ref{"cytoBand"},
					g => $ref{"GTF"},,
					t => "gene",
					chr_list => $ref{"chr_list"},
					log2fc => $cfg{"ModuleParam"}{"mRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"mRNAPval"}, 
					o => "$outDir/06_DEG/genomeCircos"
				}
			},
			argv => sub { return [ map {"$outDir/06_DEG/DESeq/read_count.$_->[0]_vs_$_->[1].DESeq.DE_results"} @mRNAContrast ] }
		},

		degPPI=>{
			prerequisite => ["mRNADESeq"],
			category => "Interaction", 
			requiredItem => ["mRNAContrast"],
			opts => sub { 
				return { 
					pair => $ref{"ppi"}, 
					log2fc => $cfg{"ModuleParam"}{"mRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"mRNAPval"}, 
					score => $cfg{"ModuleParam"}{"degPPIScore"}, 
					mode => $cfg{"ModuleParam"}{"degPPIMode"}, 
					o => "$outDir/06_DEG/ppi"
				}
			},
			argv => sub { return [ map {"$outDir/06_DEG/DESeq_Results/$_->[0]_vs_$_->[1].DESeq.xls"} @mRNAContrast ] }
		},

		mRNAEnrichment => {
			prerequisite => ["mRNADESeq"],
			category => "Enrichment", 
			requiredItem => ["mRNAContrast"],
			opts => sub { 
				return { 
					a => $ref{"Annotation"}, 
					org => $cfg{"ModuleParam"}{"enrichmentOrg"},
					o =>  "$outDir/07_Enrichment"
				}
			},
			argv => sub { return [ map {"$_->[0]_vs_$_->[1]:$outDir/06_DEG/DE_list/$_->[0]_vs_$_->[1].Up_list,$outDir/06_DEG/DE_list/$_->[0]_vs_$_->[1].Down_list"} @mRNAContrast ] }
		},

		SNP => { 
			prerequisite => ["hisat2"],
			category => "Structure", 
			requiredItem => ["samples"],
			opts => sub { 
				return { 
					dna => $ref{"DNA"}, 
					gtf => $ref{"GTF"},
					hrds => $ref{'hrds'}, 
					annoDB => $ref{'annoDB'},
					n => 12,
					o=>"$outDir/08_Structure/SNP"
				}
			},
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.bam"} @samples ] }
		},

		diffAS => { 
			prerequisite => ["hisat2"],
			category => "Structure", 
			requiredItem => ["samples", "mRNAGroup", "mRNAContrast"], 
			opts => sub { 
				return { 
					group=> "$cfgDir/mRNA_group.txt", 
					contrast=>"$cfgDir/mRNA_contrast.txt", 
					gtf=>$ref{"GTF"}, 
					l=>$cfg{"ModuleParam"}{"diffASReadLength"}, 
					libType=> $cfg{"ModuleParam"}{"str_spec"} eq "first" ? "fr-firststrand" : 
										$cfg{"ModuleParam"}{"str_spec"} eq "second" ? "fr-secondstrand" : "fr-unstranded", 
					o=>"$outDir/08_Structure/diffAS" 
				}
			},
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.bam"} @samples ] }
		},

		stringtie => {
			prerequisite => ["hisat2"],
			category => "Structure", 
			requiredItem => ["samples"],
			opts => sub { 
				return {
					gtf=>$ref{"GTF"}, 
					dna=>$ref{"DNA"}, 
					str_spec => $cfg{"ModuleParam"}{"str_spec"},
					o=>"$outDir/08_Structure/Transcript"
				} 
			},
			argv => sub { return [ map {"$_:$outDir/03_Map/$_.bam"} @samples ] }
		},

		UTR => {
			prerequisite => ["stringtie"],
			category => "Structure", 
			opts => sub { 
				return { 
					loci=> "$outDir/08_Structure/Transcript/tmp/ref_merged.loci", 
					gtf=>$ref{"GTF"}, 
					o=>"$outDir/08_Structure/UTR"
				}
			}
		},

		findPotentialLncRNA => {
			prerequisite => ["stringtie"],
			category => "novelLncRNA",
			requiredItem => ["samples"], 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					merged_gtf => "$outDir/08_Structure/Transcript/merged.gtf", 
					anno_gtf => "$outDir/08_Structure/Transcript/tmp/ref_merged.annotated.gtf",
					dna => $ref{"DNA"}, 
					species => $cfg{'ModuleParam'}{'kingdom'}, 
					o=>"$outDir/09_LncRNA/novel" 
				}
			},
			argv => sub { return [ map {"$_:$outDir/08_Structure/Transcript/$_.gtf"} @samples ] }
		},

		PLEK => { 
			prerequisite => ["findPotentialLncRNA"],
			category => "novelLncRNA", 
			lncRNASpecial => 1,
			opts => sub { return {f => "$outDir/09_LncRNA/novel/potential_lncRNA.fasta", o => "$outDir/09_LncRNA/novel/PLEK"} }
		},

		CNCI => { 
			prerequisite => ["findPotentialLncRNA"],
			category => "novelLncRNA", 
			lncRNASpecial => 1,
			opts => sub { return {f => "$outDir/09_LncRNA/novel/potential_lncRNA.fasta", o => "$outDir/09_LncRNA/novel/CNCI",species => $cfg{'ModuleParam'}{'kingdom'}} }
		},

		pfam => { 
			prerequisite => ["findPotentialLncRNA"],
			category => "novelLncRNA", 
			lncRNASpecial => 1,
			opts => sub { return {f => "$outDir/09_LncRNA/novel/potential_lncRNA.fasta", o => "$outDir/09_LncRNA/novel/pfam"} }
		},

		obtainNovelLncRNA => {
			prerequisite => ["PLEK", "CNCI", "pfam"],
			category => "novelLncRNA", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					plek =>"$outDir/09_LncRNA/novel/PLEK/PLEK.txt", 
					cnci =>"$outDir/09_LncRNA/novel/CNCI/CNCI.txt", 
					pfam =>"$outDir/09_LncRNA/novel/pfam/pfam.txt", 
					gtf => "$outDir/09_LncRNA/novel/potential_lncRNA.gtf",
					o=>"$outDir/09_LncRNA/novel" 
				}
			},
		},

		mergeKnownNovelLncRNA => {
			prerequisite => ["obtainNovelLncRNA"],
			category => "novelLncRNA", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					lncRNA_gtf=> $ref{"lncRNA_gtf"},
					novel_gtf=> "$outDir/09_LncRNA/novel/novel_lncRNA.gtf",
					g=> $ref{"DNA"},
					o=>"$outDir/09_LncRNA"
				} 
			},
		},

		newTranscript => {
			prerequisite => $cfg{"Global"}{"lncRNA"} ? ["stringtie", "mergeKnownNovelLncRNA"] : ["stringtie"],
			category => "Structure", 
			opts=> sub { 
				return { 
					gtf =>"$outDir/08_Structure/Transcript/tmp/ref_merged.annotated.gtf", 
					lnc => $cfg{"Global"}{"lncRNA"} ? "$outDir/09_LncRNA/lncRNA.gtf" : "",
					dna => $ref{"DNA"},
					track => "$outDir/08_Structure/Transcript/tmp/ref_merged.tracking",
					o=>"$outDir/08_Structure/newTranscriptAnnotation"
				}
			}
		},

		splitNewTranscriptFa => {
			prerequisite => ["newTranscript"],
			category => "Structure", 
			opts => sub { 
				return { 
					i => "$outDir/08_Structure/newTranscriptAnnotation/newTranscript.fasta", 
					n => $cfg{'ModuleParam'}{'splitNewTranscriptNum'}, 
					o => "$outDir/08_Structure/newTranscriptAnnotation/splitFa" 
				}
			}
		},

		newTranscriptBlastNR => {
			prerequisite => ["newTranscript"],
			category => "Structure", 
			opts => sub { 
				return { 
					db=>$diamond_db{'NR'}{$cfg{'ModuleParam'}{'kingdom'}}, 
					o=>"$outDir/08_Structure/newTranscriptAnnotation/NR" 
				}
			},
			argv=> sub { return [ "$outDir/08_Structure/newTranscriptAnnotation/newTranscript.fasta" ] }
		},

		newTranscriptBlast2go => {
			prerequisite => ["newTranscript"],
			category => "Structure", 
			opts => sub { 
				return { 
					db=>$diamond_db{'GO'}{$cfg{'ModuleParam'}{'kingdom'}},
					o=>"$outDir/08_Structure/newTranscriptAnnotation/GO"
				}
			},
			argv=> sub { return [ "$outDir/08_Structure/newTranscriptAnnotation/newTranscript.fasta" ] }
		},

		newTranscriptBlastEggNOG => {
			prerequisite => ["newTranscriptBlast2go"],
			category => "Structure", 
			opts => sub { 
				return { 
					db=>$diamond_db{'eggNOG'}{$cfg{'ModuleParam'}{'kingdom'}}, 
					i=>"$outDir/08_Structure/newTranscriptAnnotation/", 
					o=>"$outDir/08_Structure/newTranscriptAnnotation/eggNOG"
				}
			},
			argv=> sub { return [ "$outDir/08_Structure/newTranscriptAnnotation/newTranscript.fasta" ] }
		},
		newTranscriptBlastKEGG => {
			prerequisite => ["newTranscript"],
			category => "Structure", 
			opts => sub { 
				return { 
					db=>$diamond_db{'KEGG'}{$cfg{'ModuleParam'}{'kingdom'}}, 
					o=>"$outDir/08_Structure/newTranscriptAnnotation/KEGG"
				}
			},
			argv=> sub { return [ "$outDir/08_Structure/newTranscriptAnnotation/newTranscript.fasta" ] }
		},

		newTranscriptBlastSwissprot => {
			prerequisite => ["newTranscript"],
			category => "Structure", 
			opts=> sub { 
				return {
					db=>$diamond_db{'swissprot'}, 
					o=>"$outDir/08_Structure/newTranscriptAnnotation/Swissprot"		
				}		
			},
			argv=> sub { return [ "$outDir/08_Structure/newTranscriptAnnotation/newTranscript.fasta" ] }
		},

		newTranscriptMergeAnnotation => {
			prerequisite => ["newTranscriptBlastNR", "newTranscriptBlast2go", "newTranscriptBlastEggNOG", "newTranscriptBlastSwissprot"],
			category => "Structure", 
			opts => sub { 
				return { 
					u=>"$outDir/08_Structure/newTranscriptAnnotation/newTranscript.fasta", 
					n=>"$outDir/08_Structure/newTranscriptAnnotation/NR/table", 
					g=>"$outDir/08_Structure/newTranscriptAnnotation/GO/b2g_result.annot",
					k=>"$outDir/08_Structure/newTranscriptAnnotation/KEGG/ko.txt",
					e=>"$outDir/08_Structure/newTranscriptAnnotation/eggNOG/eggNOG.result",
					s =>"$outDir/08_Structure/newTranscriptAnnotation/Swissprot/swissprot.tophit",
					tmp=>"$outDir/08_Structure/newTranscriptAnnotation/newTranscript.tmp",
					o=>"$outDir/08_Structure/newTranscriptAnnotation",
				}
			} 
		},

		lncRNAExpression =>{
			prerequisite => ["mergeKnownNovelLncRNA"],
			category => "Expression", 
			requiredItem => ["samples"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
#					gtf => $ref{"GTF"},
					gtf => "$outDir/08_Structure/Transcript/merged.gtf",
					lnc => "$outDir/09_LncRNA/lncRNA.gtf",
					a => "$outDir/09_LncRNA/lncRNA_Annotation.xls",
					o =>  "$outDir/09_LncRNA/expression"
				}
			},
			argv=> sub { return [ map {"$_:$outDir/03_Map/$_.bam"} @samples ] }
		},

		lncRNA_violin => { 
			prerequisite => ["lncRNAExpression"],
			category => "Expression", 
			module=> "violin", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					fpkm => "$outDir/09_LncRNA/expression/FPKM.xls", 
					o => "$outDir/09_LncRNA/expression/picture"
				}
			}
		},

		lncRNA_density => { 
			prerequisite => ["lncRNAExpression"],
			category => "Expression", 
			module=> "density", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					fpkm => "$outDir/09_LncRNA/expression/FPKM.xls", 
					o => "$outDir/09_LncRNA/expression/picture"
				}
			}
		},

		lncRNA_correlation => { 
			prerequisite => ["lncRNAExpression"],
			category => "Expression", 
			module=> "correlation", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					fpkm => "$outDir/09_LncRNA/expression/FPKM.xls", 
					o => "$outDir/09_LncRNA/expression/picture"
				}
			}
		},

		lncRNA_PCA => { 
			prerequisite => ["lncRNAExpression"],
			category => "Expression", 
			module=> "PCA", 
			requiredItem => ["lncRNAGroup"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					r => "$outDir/09_LncRNA/expression/transcript_count", 
					g=> "$cfgDir/lncRNA_group.txt", 
					o => "$outDir/09_LncRNA/expression/picture"
				}
			}
		},

		lncRNA_upsetForExpGeneInSamples => { 
			prerequisite => ["lncRNAExpression"],
			category => "Expression", 
			module=> "upsetForExpGeneInSamples", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					fpkm => "$outDir/09_LncRNA/expression/FPKM.xls", 
					o => "$outDir/09_LncRNA/expression/picture"
				}
			}
		},

		lncRNA_geneNumOfExpLevel => { 
			prerequisite => ["lncRNAExpression"],
			category => "Expression", 
			module=> "geneNumOfExpLevel", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					fpkm => "$outDir/09_LncRNA/expression/FPKM.xls", 
					o => "$outDir/09_LncRNA/expression/picture"
				}
			}
		},

		lncRNADESeq => {
			prerequisite => ["lncRNAExpression"],
			category => "DE", 
			requiredItem => ["lncRNAGroup", "lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					i => "$outDir/09_LncRNA/expression/transcript_count",
					g => "$cfgDir/lncRNA_group.txt",
					c => "$cfgDir/lncRNA_contrast.txt",
					a => "$outDir/09_LncRNA/lncRNA_Annotation.xls",
					lnc=> "$outDir/09_LncRNA/lncRNA.gtf",
					log2fc => $cfg{"ModuleParam"}{"lncRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"lncRNAPval"},
					o =>  "$outDir/09_LncRNA/DEG"
				}
			}
		},

		lncRNA_heatmap => {
			prerequisite => ["lncRNADESeq"],
			category => "DE", 
			module => "heatmap",
			requiredItem => ["lncRNAGroup", "lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					fpkm => "$outDir/09_LncRNA/expression/FPKM.xls", 
					g=>"$cfgDir/lncRNA_group.txt", 
					log2fc => $cfg{"ModuleParam"}{"lncRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"lncRNAPval"}, 
					o => "$outDir/09_LncRNA/DEG/heatmap"
				}
			},
			argv => sub { return [ map {"$outDir/09_LncRNA/DEG/DESeq/transcript_count.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @lncRNAContrast ] }
		},

		lncRNA_trend => {
			prerequisite => ["lncRNADESeq"],
			category => "DE", 
			module => "trend",
			requiredItem => ["lncRNAGroup", "lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					fpkm => "$outDir/09_LncRNA/expression/FPKM.xls", 
					g=>"$cfgDir/lncRNA_group.txt", 
					log2fc => $cfg{"ModuleParam"}{"lncRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"lncRNAPval"}, 
					o => "$outDir/09_LncRNA/DEG/trend"
				}
			},
			argv => sub { return [ map {"$outDir/09_LncRNA/DEG/DESeq/transcript_count.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @lncRNAContrast ] }
		},

		lncRNA_venn => {
			prerequisite => ["lncRNADESeq"],
			category => "DE", 
			module => "venn",
			requiredItem => ["lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					log2fc => $cfg{"ModuleParam"}{"lncRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"lncRNAPval"}, 
					o => "$outDir/09_LncRNA/DEG/venn",
					a => "$outDir/09_LncRNA/lncRNA_Annotation.xls"
				}
			},
			argv => sub { return [ map {"$outDir/09_LncRNA/DEG/DESeq/transcript_count.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @lncRNAContrast ] }
		},

		lncRNA_V_MA => {
			prerequisite => ["lncRNADESeq"],
			category => "DE", 
			module => "V_MA",
			requiredItem => ["lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					log2fc => $cfg{"ModuleParam"}{"lncRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"lncRNAPval"}, 
					o => "$outDir/09_LncRNA/DEG/V_MA" 
				}
			},
			argv => sub { return [ map {"$outDir/09_LncRNA/DEG/DESeq/transcript_count.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @lncRNAContrast ] }
		},

		lncRNAGenomeCircos=>{
			prerequisite => ["lncRNADESeq"],
			category => "DE", 
			module => "genomeCircos",
			requiredItem => ["lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					c => $ref{"cytoBand"},
					g => "$outDir/09_LncRNA/lncRNA.gtf",
					t => "transcript",
					chr_list => $ref{"chr_list"},
					log2fc => $cfg{"ModuleParam"}{"lncRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"lncRNAPval"}, 
					o => "$outDir/09_LncRNA/DEG/genomeCircos"
				}
			},
			argv => sub { return [ map {"$outDir/09_LncRNA/DEG/DESeq/transcript_count.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @lncRNAContrast ] }
		},

		lncRNACisTarget => {
			prerequisite => ["mergeKnownNovelLncRNA"],
			category => "lncRNATarget", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					r => $ref{"GTF"},
					lnc => "$outDir/09_LncRNA/lncRNA.gtf",
					a => $ref{"Annotation"},
					o =>  "$outDir/09_LncRNA/mRNALncRNACis"
				}
			},
		},

		lncRNATransTarget => {
			prerequisite => ["mRNAExpression", "lncRNAExpression"],
			category => "lncRNATarget", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					A => "$outDir/09_LncRNA/expression/FPKM.xls", 
					B =>"$outDir/05_Expression/fpkm", 
					a => $ref{"Annotation"},
					p => $cfg{"ModuleParam"}{"lncRNATransTargetPval"},
					r => $cfg{"ModuleParam"}{"lncRNATransTargetCorrelation"}, 
					o => "$outDir/09_LncRNA/mRNALncRNATrans"
				}
			},
		},

		compareMrnaAndLncRNA => {
			prerequisite => ["mergeKnownNovelLncRNA"],
			category => "lncRNATarget", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					ref =>$ref{"GTF"}, 
					lnc => "$outDir/09_LncRNA/lncRNA.gtf", 
					o => "$outDir/09_LncRNA/compareMrnaAndLncRNA"
				}
			},
		},

		DELncRNACisTargetNetWork => {
			prerequisite => ["lncRNACisTarget", "mRNADESeq", "lncRNADESeq"],
			category => "lncRNATarget", 
			requiredItem => ["lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					cis => "$outDir/09_LncRNA/mRNALncRNACis/cis_target.xls",
					mRNALog2fc => $cfg{"ModuleParam"}{"mRNALog2fc"},
					mRNAPval => $cfg{"ModuleParam"}{"mRNAPval"}, 
					lncRNALog2fc => $cfg{"ModuleParam"}{"lncRNALog2fc"},
					lncRNAPval => $cfg{"ModuleParam"}{"lncRNAPval"}, 
					mRNAMode => $cfg{"ModuleParam"}{"DELncRNACisTargetNetWorkMrnaMode"}, 
					o =>  "$outDir/09_LncRNA/mRNALncRNACis/Network" 
				}
			},
			argv => sub { return [ map {"$_->[0]_vs_$_->[1]:$outDir/06_DEG/DESeq/read_count.$_->[0]_vs_$_->[1].DESeq.DE_results,$outDir/09_LncRNA/DEG/DESeq/transcript_count.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @lncRNAContrast ] }
		},

		DELncRNATransTargetNetWork => {
			prerequisite => ["lncRNATransTarget", "mRNADESeq", "lncRNADESeq"],
			category => "lncRNATarget", 
			requiredItem => ["lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					trans => "$outDir/09_LncRNA/mRNALncRNATrans/trans_target.xls",
					mRNALog2fc => $cfg{"ModuleParam"}{"mRNALog2fc"},
					mRNAPval => $cfg{"ModuleParam"}{"mRNAPval"}, 
					lncRNALog2fc => $cfg{"ModuleParam"}{"lncRNALog2fc"},
					lncRNAPval => $cfg{"ModuleParam"}{"lncRNAPval"}, 
					mRNAMode => $cfg{"ModuleParam"}{"DELncRNATransTargetNetWorkMrnaMode"}, 
					o =>  "$outDir/09_LncRNA/mRNALncRNATrans/Network" 
				}
			},
			argv => sub { return [ map {"$_->[0]_vs_$_->[1]:$outDir/06_DEG/DESeq/read_count.$_->[0]_vs_$_->[1].DESeq.DE_results,$outDir/09_LncRNA/DEG/DESeq/transcript_count.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @lncRNAContrast ] }
		},

		DELncRNACisTarget => {
			prerequisite => ["lncRNACisTarget", "lncRNADESeq"],
			category => "lncRNATarget", 
			requiredItem => ["lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					i => "$outDir/09_LncRNA/mRNALncRNACis/cis_target.xls",
					g => "$outDir/09_LncRNA/lncRNA.gtf", 
					log2fc => $cfg{"ModuleParam"}{"lncRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"lncRNAPval"}, 
					o =>  "$outDir/09_LncRNA/mRNALncRNACis/DELncRNACisTarget" 
				}
			},
			argv => sub { return [ map {"$outDir/09_LncRNA/DEG/DESeq/transcript_count.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @lncRNAContrast ] }
		},

		DELncRNATransTarget => {
			prerequisite => ["lncRNATransTarget", "lncRNADESeq"],
			category => "lncRNATarget", 
			requiredItem => ["lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					trans => "$outDir/09_LncRNA/mRNALncRNATrans/trans_target.xls",
					log2fc => $cfg{"ModuleParam"}{"lncRNALog2fc"},
					pval => $cfg{"ModuleParam"}{"lncRNAPval"}, 
					o =>  "$outDir/09_LncRNA/mRNALncRNATrans/DELncRNATransTarget" 
				}
			},
			argv => sub { return [ map {"$outDir/09_LncRNA/DEG/DESeq/transcript_count.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @lncRNAContrast ] }
		},

		DELncRNACisTargetEnrichment => {
			prerequisite => ["DELncRNACisTarget"],
			category => "Enrichment", 
			module => "lncRNAEnrichment",
			requiredItem => ["lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					a => $ref{"Annotation"}, 
					org => $cfg{"ModuleParam"}{"enrichmentOrg"},
					o =>  "$outDir/09_LncRNA/mRNALncRNACis/Enrichment"
				}
			},
			argv => sub { return [ map {"$_->[0]_vs_$_->[1]:$outDir/09_LncRNA/mRNALncRNACis/DELncRNACisTarget/$_->[0]_vs_$_->[1].DE_lncRNA_target_id"} @lncRNAContrast ] }
		},

		DELncRNATransTargetEnrichment => {
			prerequisite => ["DELncRNATransTarget"],
			category => "Enrichment", 
			module => "lncRNAEnrichment",
			requiredItem => ["lncRNAContrast"],
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					a => $ref{"Annotation"}, 
					org => $cfg{"ModuleParam"}{"enrichmentOrg"},
					o =>  "$outDir/09_LncRNA/mRNALncRNATrans/Enrichment"
				}
			},
			argv => sub { return [ map {"$_->[0]_vs_$_->[1]:$outDir/09_LncRNA/mRNALncRNATrans/DELncRNATransTarget/$_->[0]_vs_$_->[1].DE_lncRNA_target_id"} @lncRNAContrast ] }
		},

		lncRNAMiRNA => {
			prerequisite => ["mergeKnownNovelLncRNA"],
			category => "Interaction", 
			lncRNASpecial => 1,
			opts => sub { 
				return { 
					mir => $ref{"matureMiRNA"},
					species => $cfg{'ModuleParam'}{'kingdom'},
					t => "$outDir/09_LncRNA/lncRNA.fasta",
					o =>  "$outDir/09_LncRNA/miRNA_lncRNA"
				}
			},
		},
	};
}
=pod
		cpc => { 
			prerequisite => ["findPotentialLncRNA"],
			category => "novelLncRNA", 
			lncRNASpecial => 1,
			opts => sub { return {f => "$outDir/09_LncRNA/novel/potential_lncRNA.fasta", o => "$outDir/09_LncRNA/novel/cpc"} }
		},
=cut

sub report{
	return unless $cfg{"Report"}{"report"};
	INFO("creating report begins.");

	validateFile("$outDir/report_tmp/project_info.txt", "$outDir/report_tmp/library_info.txt");

	my $command = "cp -r $outDir/report_tmp/ $outDir/Tables".
		" && perl $SCRIPT_PATH->{'report-conventional_report'} -v $cfgDir/variable_cfg.ini -i $outDir -o $outDir/report -type ".( $cfg{"Global"}{"lncRNA"} ? "LncRNA" : "mRNA" ) ;
		#" && cp -r $ref{'DNA'} $outDir/report/result/Ref_Genome/IGV/".
		#" && cp -r $ref{'GTF'} $outDir/report/result/Ref_Genome/IGV/";
	execCommand($command);

	INFO("creating report done.");
}

1;
