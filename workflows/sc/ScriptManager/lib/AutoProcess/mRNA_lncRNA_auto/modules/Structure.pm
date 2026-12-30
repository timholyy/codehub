package modules::Structure;

use strict;
use warnings;
use Exporter;
use Carp qw(cluck);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path getcwd);

use ScriptManager;
use PerlPackage::deGroupContrast::deGroupContrast;

our @ISA = qw(Exporter);
our @EXPORT = qw(modules);
our @EXPORT_OK = qw(modules);

our $modules ={
	# category: Structure
	"SNP" => {
		opts => {
			dna=> {help_text => "reference.fasta", type=>"file", required=>1},
			gtf => {help_text => "reference.gtf", type=>"file", required=>1},
			hrds => {help_text => "hrds.txt", type=>"file", required=>1},
			n => {help_text => "threads number for run VarScan", type=>"int", default=>10},
			annoDB => {help_text => "database directory of annovar, containing Anno_refGene.txt and Anno_refGeneMrna.fa", type=>"dir", required=>1},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'Structure-runVarScanParallel'} -dna $opts{'dna'} -hrds $opts{'hrds'} -n $opts{'n'} -o $opts{'o'} ".join(" ", @argv);
                        $self->commandController($command, submit=>1,memory => "40G" );

			$self->checkInterFile("$opts{'o'}/variants.vcf");

			$command="perl $SCRIPT_PATH->{'Structure-run_annovar'} -annoDB $opts{'annoDB'} -gtf $opts{'gtf'} -vcf $opts{'o'}/variants.vcf -o $opts{'o'}".
								" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/indel.xls -o $opts{'o'}/indel.xlsx -desc INDEL".
								" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/snp.xls -o $opts{'o'}/snp.xlsx -desc SNP".
								" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/result.stat.txt -o $opts{'o'}/result.stat.xlsx";
			$self->commandController($command, cmdName=>"annovar", submit=>1,memory => "40G");
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;
			return {
				rm => {
					file => [ 
						( map { "$opts{'o'}/$_\_mutation.pdf"} @samples ),
						( map { "$opts{'o'}/$_\_mutation.png"} @samples ),
						( map { "$opts{'o'}/$_.mutation.stat"} @samples ),
						"$opts{'o'}/funcElement.stat",
						"$opts{'o'}/head",
						"$opts{'o'}/indel.xlsx",
						"$opts{'o'}/result.stat.xlsx",
						"$opts{'o'}/sample_list",
						"$opts{'o'}/snp.xlsx",
					 ],
					 dir => [
					 	"$opts{'o'}/splitBam",
					 	"$opts{'o'}/splitVcf",
					 ]
				},
				zip => {
					file => [ 
						"$opts{'o'}/variants.vcf",
					]
				}
			};
		}
	},

	# category: Structure
	"stringtie" => {
		opts => {
			gtf => {help_text => "reference.gtf", type=>"file", required=>1},
			dna => {help_text => "reference.fasta", type=>"file", required=>1},
			str_spec => {help_text => "strand specific, first or second or no, default %default", type=>"str", default=>"no"},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

			my @commands = map { "$PATH_IN_ENV->{'stringtie'} $bam{$_} -o $opts{'o'}/$_.gtf -p 16 -G $opts{'gtf'}" } @samples;
			$self->commandController(\@commands, submit=>1, p=>2);
			
			$self->checkInterFile(map {"$opts{'o'}/$_.gtf"} @samples);
			my $tar_gtf="cd $opts{'o'} && tar -zcf all.gtf.gz ".join(" ",map{"$_.gtf"}@samples);
			$tar_gtf.="\nawk 'BEGIN{print \"Chr\\tSource\\tFeature\\tStart\\tEnd\\tScore\\tStand\\tFrame\\tAttribute\"}FNR<101{print}' $opts{'o'}/$samples[0].gtf  > $opts{'o'}/example.gtf ";
			my $command="$PATH_IN_ENV->{'stringtie'} --merge".
					( $opts{'str_spec'} eq "first" ? " --rf " : 
						$opts{'str_spec'} eq "second" ? " --fr " : " " ).
					 "-G $opts{'gtf'} -o $opts{'o'}/merged.gtf ".join(" ", map { "$opts{'o'}/$_.gtf" } @samples).
								" && mkdir -p $opts{'o'}/tmp".
								" && $PATH_IN_ENV->{'gffcompare'} -r $opts{'gtf'} -s $opts{'dna'} -o $opts{'o'}/tmp/ref_merged $opts{'o'}/merged.gtf";
			$self->commandController([$tar_gtf,$command], cmdName=>"stringtieMerge", submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;

			return {
				rm => {
					file => [ 
						( map { "$opts{'o'}/merged_sample.$_.gtf.refmap"} @samples ),
						( map { "$opts{'o'}/merged_sample.$_.gtf.tmap"} @samples ),
						"$opts{'o'}/ref_merged.merged.gtf.refmap",
						"$opts{'o'}/ref_merged.merged.gtf.tmap",
						"$opts{'o'}/merged.gtf",
					 ],
					dir => [ "$opts{'o'}/tmp" ]
				},
				zip => {
					file => [ 
						( map { "$opts{'o'}/$_.gtf"} @samples ),
					 ],
				}
			};
		}
	},

	# category: Structure
	# This module will use gffread to abstract exon sequence from NewTranscript.gtf for annotation.
	# The reason to abstract exon sequence instead of CDS is that 
	# there is no CDS feature in NewTranscript.gtf, which comes from gffcmp.combined.gtf.	
	"newTranscript" => {
		opts => {
			gtf => {help_text => "ref_merged.annotated.gtf", type=>"file", required=>1},
			dna => {help_text => "reference.fasta", type=>"file", required=>1},
			track => {help_text => "ref_merged.tracking", type=>"file", required=>1},
			lnc => {help_text => "lncRNA.gtf", type=>"file"},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command="perl $SCRIPT_PATH->{'Structure-obtainNewTranscript'}".
								" -gtf $opts{'gtf'}".	#$out_dir/07_Structure/Transcript/gffcmp.combined.gtf
								" -dna $opts{'dna'}". #$out_dir/07_Structure/Transcript/gffcmp.tracking
								" -track $opts{'track'}". #$out_dir/07_Structure/Transcript/gffcmp.tracking
								( $opts{'lnc'} ? " -lnc $opts{'lnc'}" : ""). #$out_dir/07_Structure/Transcript/gffcmp.stats
								" -o $opts{'o'}"; #$out_dir/07_Structure/Transcript
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/newTranscript.tmp",
					 ],
				},
				zip => {
					file => [ 
						"$opts{'o'}/newTranscript.fasta",
						"$opts{'o'}/newTranscript.gtf",
					 ],
				}
			};
		}
	},

	# category: Structure
	"splitNewTranscriptFa" => {
		opts => {
			i => {help_text => "input fasta", type=>"file", required=>1},
			n => {help_text => "split file number, default %default", type=>"int", default=> 10},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command="perl $SCRIPT_PATH->{'Tools-split_fa'} -i $opts{'i'} -n $opts{'n'} -o $opts{'o'}";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					dir => [ $opts{'o'} ]
				},
			};
		}
	},

	# category: Structure
	"newTranscriptBlastNR" => {
		opts => {
			db => {help_text => "nr db", type=>"str", required=>1},
		},
		argv => 1,
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @commands = map { 
				"$PATH_IN_ENV->{'diamond'} ".
						"blastx".
						" -q $argv[$_]". 
						" -d $opts{'db'}". #$config{'swissprot'}
						" -o $opts{'o'}/blast.nr.xml".
						" -e 0.00001 -f 5 -p 20 --more-sensitive --max-target-seqs 5"
			} (0..$#argv);
			$self->commandController(\@commands, submit=>1, p=>8,memory => "40G");

			$self->checkInterFile(map { "$opts{'o'}/blast.nr.xml"}  (0..$#argv));

			my $command = "perl $SCRIPT_PATH->{'Annotation-blastXmlParser'} $opts{'o'}/blast.nr.xml $opts{'o'}/table".
						" && perl $SCRIPT_PATH->{'Annotation-NR_tophit_stat'} -i $opts{'o'}/table -o $opts{'o'}".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/unigene.tophit.evalue_identity.xls -o $opts{'o'}/evalue_identity.stat.xlsx".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/unigene.tophit.species.xls -o $opts{'o'}/species.stat.xlsx";
			$self->commandController($command, cmdName=>"newTranscriptBlastNrStat", submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/NR_evalue_distribution.pdf",
						"$opts{'o'}/NR_evalue_distribution.png",
						"$opts{'o'}/NR_identity_distribution.pdf",
						"$opts{'o'}/NR_identity_distribution.png",
						"$opts{'o'}/NR_species_distribution.pdf",
						"$opts{'o'}/NR_species_distribution.png",
						"$opts{'o'}/table",
						"$opts{'o'}/unigene.blast_tophit.xls",
						"$opts{'o'}/unigene.tophit.evalue_identity.xls",
						"$opts{'o'}/unigene.tophit.species.xls",
						"$opts{'o'}/evalue_identity.stat.xlsx",
						"$opts{'o'}/species.stat.xlsx",
					],
					dir => [ "$opts{'o'}/tmp" ]
				},
				zip => {
					file => [ "$opts{'o'}/blast.nr.xml" ]
				}
			};
		}
	},
	"newTranscriptBlastKEGG" => {
		opts => {
			db => {help_text => "nr db", type=>"str", required=>1},
		},	
		argv => 1,
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};
			my @commands = map { 
				"$PATH_IN_ENV->{'diamond'} ".
						"blastx".
						" -q $argv[$_]". 
						" -d $opts{'db'}". #$config{'swissprot'}
						" -o $opts{'o'}/blast.kegg.results".
						" -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 5"
			} (0..$#argv);
			$self->commandController(\@commands, submit=>1, p=>8,memory => "40G");

			$self->checkInterFile(map { "$opts{'o'}/blast.kegg.results"}  (0..$#argv));

			my $command = "source $PATH_IN_ENV->{'conda_activate'} kobas".
						" && kobas-annotate -k $PATH_IN_ENV->{'kobas_db'} -i $opts{'o'}/blast.kegg.results -t blastout:tab -s ko -o $opts{'o'}/kobas.txt".
						" && cut -f 1 -d '|' $opts{'o'}/kobas.txt|grep None -v > $opts{'o'}/ko.txt";
			$self->commandController($command, cmdName=>"newTranscriptKOBAS", submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/ko.txt",
					],
					dir => [ "$opts{'o'}/tmp" ]
				},
				zip => {
					file => [ "$opts{'o'}/blast.blast.kegg.results" ]
				}
			};
		}
	},

	# category: Structure
	"newTranscriptBlastEggNOG" => {
		opts => {
			db => {help_text => "nr db", type=>"str", required=>1},
		},
		argv => 1,
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			#my @commands = map { 
			#	"$PATH_IN_ENV->{'diamond'} ".
			#			"blastx".
			#			" -q $argv[$_]". 
			#			" -d $opts{'db'}". 
			#			" -o $opts{'o'}/blast.eggNOG.result".
			#			" -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 5"
			#} (0..$#argv);

			#$self->commandController(\@commands, submit=>1, p=>8);

			#$self->checkInterFile(map { "$opts{'o'}/blast.eggNOG.result"}  (0..$#argv));

			my $command = "sh $SCRIPT_PATH->{'Annotation-eggnog_mapper_stat'} $opts{'i'}/GO/tmp/Annotation.emapper.annotations  $opts{'o'} \n".
			#my $command = "sh /Business/psn_company/t01/public/ScriptManager/lib/Annotation/eggnog_mapper_stat/eggnog_mapper.sh  $opts{'i'}/GO/tmp/Annotation.emapper.annotations > $opts{'o'}/eggNOG.result \n".
						"Rscript $SCRIPT_PATH->{'Annotation-eggNOGClassBarplot'} $opts{'o'}/eggNOG.catogery.txt $opts{'o'}/eggNOG.catogery.png".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/eggNOG.catogery.txt -o $opts{'o'}/eggNOG.catogery.xlsx";
			$self->commandController($command, cmdName=>"newTranscriptBlastEggnogStat", submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/eggNOG.catogery.pdf",
						"$opts{'o'}/eggNOG.catogery.png",
						"$opts{'o'}/eggNOG.catogery.txt",
						"$opts{'o'}/eggNOG.result",
					],
				},
				zip => {
					file => [ "$opts{'o'}/blast.eggNOG.result" ]
				}
			};
		}
	},

	# category: Structure
	"newTranscriptBlastSwissprot" => {
		opts => {
			db => {help_text => "nr db", type=>"str", required=>1},
		},	
		argv => 1,
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @commands = map { 
				"$PATH_IN_ENV->{'diamond'} ".
						"blastx".
						" -q $argv[$_]". 
						" -d $opts{'db'}". #$config{'swissprot'}
						" -o $opts{'o'}/blast.swissprot.xml".
						" -e 0.00001 -f 5 -p 20 --more-sensitive --max-target-seqs 5"
			} (0..$#argv);
			$self->commandController(\@commands, submit=>1, p=>8,memory => "40G");

			$self->checkInterFile(map { "$opts{'o'}/blast.swissprot.xml"}  (0..$#argv));

			my $command = "perl $SCRIPT_PATH->{'Annotation-blastXmlParser'} $opts{'o'}/blast.swissprot.xml $opts{'o'}/swissprot.table".
						" && awk '{if(!a[\$1]){print;a[\$1]=1}}' $opts{'o'}/swissprot.table > $opts{'o'}/swissprot.tophit".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/swissprot.tophit -o $opts{'o'}/Swissprot.xlsx";
			$self->commandController($command, cmdName=>"newTranscriptBlastSwissprotStat", submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/swissprot.table",
						"$opts{'o'}/swissprot.tophit",
					],
					dir => [ "$opts{'o'}/tmp" ]
				},
				zip => {
					file => [ "$opts{'o'}/blast.swissprot.xml" ]
				}
			};
		}
	},

	# category: Structure
	"newTranscriptBlast2go" => {
		opts => {
		},
		argv => 1,
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $b2g_dir=$PATH_IN_ENV->{'eggnog_mapper'};
			my $command="mkdir -p $opts{'o'}/tmp";
			my @commands = map { 
				"source /Business/psn_company/t10/software/miniconda3/bin/activate eggnog-mapper ".
						" && $b2g_dir -i $argv[$_] --output Annotation --output_dir $opts{'o'}/tmp -m diamond ".
						" --data_dir $opts{'db'} ". 
						" --genepred search --itype genome --cpu 16 --evalue 0.00001 --go_evidence all --usemem --override --dbmem"
			} (0..$#argv);
			$self->commandController($command, cmdName=>"CorrectAndsplitNewTranscriptBlast2go");
			$self->commandController(\@commands, submit=>1, p=>8,memory => "80G");		
			$command = "cat  $opts{'o'}/tmp/Annotation.emapper.annotations|cut -f1,10|grep -v \"^#\"|grep -vP \"\\t-\"| sed 's/_[0-9][0-9]\\tGO/\\tGO/' |sed 's/_[0-9]\\tGO/\\tGO/'|awk '{if(!a[\$1]){print;a[\$1]=1}}' |awk '{FS=OFS=\"\\t\"}{split(\$2,aa,\",\");for (i in aa){print \$1\"\\t\"aa[i]}}' > $opts{'o'}/b2g_result.annot";
			$self->commandController($command, cmdName=>"mergeNewTranscriptBlast2go");

		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					dir => [ 
						"$opts{'o'}/tmp",
					]
				},
				zip => {
					file => [ "$opts{'o'}/b2g_result.annot" ]
				}
			};
		}
	},

	"newTranscriptMergeAnnotation" => {
		opts => {
			u => {help_text => "query.fasta", type=>"file", required=>1},
			n => {help_text => "NR/table", type=>"file", required=>1},
			g => {help_text => "GO/b2g_result.annot", type=>"file", required=>1},
			k => {help_text => "KEGG/ko.txt", type=>"file", required=>1},
			e => {help_text => "eggNOG/eggNOG.result", type=>"file", required=>1},
			s => {help_text => "Swissprot/swissprot.tophit", type=>"file", required=>1},
			tmp => {help_text => "newTranscript.tmp", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command="perl $SCRIPT_PATH->{'Annotation-mergeAnnotation'} -o $opts{'o'}".
										" -u $opts{'u'}".
										" -n $opts{'n'}".
										" -g $opts{'g'}".
										" -k $opts{'k'}".
										" -e $opts{'e'}".
										" -s $opts{'s'}".
										" && perl $SCRIPT_PATH->{'Enrichment-creat_gaf'} -annotation $opts{'o'}/Annotation.result.xls -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $opts{'o'}/GO/annotation.gaf".
										" && perl $SCRIPT_PATH->{'Annotation-GO_level2'} -gaf $opts{'o'}/GO/annotation.gaf -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $opts{'o'}/GO".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/GO/GO_level2.xls -o $opts{'o'}/GO/GO_level2.xlsx".
										" && perl $SCRIPT_PATH->{'Annotation-kegg_level2'} -Annotation $opts{'o'}/Annotation.result.xls -out_dir $opts{'o'}/KEGG".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/KEGG/kegg.txt -o $opts{'o'}/KEGG/KEGG_level2.xlsx".
										" && perl $SCRIPT_PATH->{'Structure-mergeNewTranscriptTmpAndAnnotation'} -tmp $opts{'tmp'} -anno $opts{'o'}/Annotation.result.xls -o $opts{'o'}/newTranscript.Annotation.xls".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/newTranscript.Annotation.xls -o $opts{'o'}/newTranscript.Annotation.xlsx".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/annotation.summary.xls -o $opts{'o'}/annotation.summary.xlsx";
			$self->commandController($command, submit=>0);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/Annotation.distribution.pdf",
						"$opts{'o'}/Annotation.distribution.png",
						"$opts{'o'}/Annotation.result.xls",
						"$opts{'o'}/annotation.summary.xls",
						"$opts{'o'}/annotation.summary.xlsx",
						"$opts{'o'}/GO/annotation.gaf",
						"$opts{'o'}/GO/GO_level2.xls",
						"$opts{'o'}/GO/GO_level2.pdf",
						"$opts{'o'}/GO/GO_level2.pdf.png",
						"$opts{'o'}/GO/list",
						"$opts{'o'}/KEGG/KEGG.pdf",
						"$opts{'o'}/KEGG/KEGG.png",
						"$opts{'o'}/KEGG/kegg.txt",
						"$opts{'o'}/KEGG/KEGG_level2.xlsx",
						"$opts{'o'}/KEGG/pathway.txt",
					],
					dir => [ 
						"$opts{'o'}/term_C",
						"$opts{'o'}/term_F",
						"$opts{'o'}/term_P",
					]
				},
				zip => {
					file => [ "$opts{'o'}/KEGG/ko.txt" ]
				}
			};
		}
	},

	"UTR" => {
		opts => {
			loci => {help_text => "query.fasta", type=>"file", required=>1},
			gtf => {help_text => "NR/table", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command="perl $SCRIPT_PATH->{'Structure-UTR_search'}".
									" -loci $opts{'loci'}". #
									" -gtf $opts{'gtf'}". #$db_cfg{'GTF'}
									" -o $opts{'o'}/UTR_result".
									" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/UTR_result -o $opts{'o'}/UTR_result.xlsx -desc UTR";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ "$opts{'o'}/UTR_result.xlsx" ]
				},
				zip => {
					file => [ "$opts{'o'}/UTR_result" ]
				}
			};
		}
	},

	"diffAS" => {
		opts => {
			group => {help_text => "group.txt", type=>"file", required=>1},
			contrast => {help_text => "contrast.txt", type=>"file"},
			gtf => {help_text => "reference.gtf", type=>"file", required=>1},
			l => {help_text => "read length, default %default", type=>"int", default=>151},
			libType => {help_text => "fr-firststrand or fr-secondstrand or fr-unstranded, default %default", type=>"str", default=>"fr-unstranded"},
		},
		argv=>1,
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

	        my @contrast = $opts{'contrast'} ? readContrast($opts{'contrast'}) : createContrast($opts{'group'}) ;

	        my %group = %{ readGroup($opts{'group'}) };
=pod
	        if($CUR_SERVER eq "yz2"){
		        my @commands = map {
						"mkdir -p $opts{'o'}/$_->[0]_vs_$_->[1]".
						" && echo '".join(",", map { $bam{$_} } @{$group{$_->[1]}} )."' > $opts{'o'}/$_->[0]_vs_$_->[1]/b1.txt".
						" && echo '".join(",", map { $bam{$_} } @{$group{$_->[0]}} )."' > $opts{'o'}/$_->[0]_vs_$_->[1]/b2.txt"
				} @contrast;
				$self->commandController(\@commands, cmdName=>"prepareForRmats");

				# This step should be executed separately because it could only run in gydocker environment.
				# Commands like ' cmd1 && cmd2 ' will cause error in gydocker.
				# R is not installed in gydocker too, so $SCRIPT_PATH->{'Structure-rMatsForDiffAS'} can't be 
				# run in gydocker
		        @commands = map {
						"python $PATH_IN_ENV->{'rmats'} --b1 $opts{'o'}/$_->[0]_vs_$_->[1]/b1.txt --b2 $opts{'o'}/$_->[0]_vs_$_->[1]/b2.txt --gtf $opts{'gtf'} --od $opts{'o'}/$_->[0]_vs_$_->[1]/rMats -t paired --readLength $opts{'l'} --libType $opts{'libType'}" 
				} @contrast;

				$self->commandController(\@commands, submit=>1, 
					gydocker =>1, 
					image => "/YZGROUP4/STORAGE/gydockerImageRepo/rmats_v2.gim"
				);

				$self->checkInterFile(map { "$opts{'o'}/$_->[0]_vs_$_->[1]/rMats/A3SS.MATS.JC.txt"} @contrast);

				@commands = map {
						"perl $SCRIPT_PATH->{'Structure-rMatsForDiffAS'} ".
										" -skipRmats ".
										" -o $opts{'o'}/$_->[0]_vs_$_->[1]".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$_->[0]_vs_$_->[1]/A3SS.txt -o $opts{'o'}/$_->[0]_vs_$_->[1]/A3SS.xlsx -desc rMATS_A3SS".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$_->[0]_vs_$_->[1]/A5SS.txt -o $opts{'o'}/$_->[0]_vs_$_->[1]/A5SS.xlsx -desc rMATS_A5SS".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$_->[0]_vs_$_->[1]/SE.txt -o $opts{'o'}/$_->[0]_vs_$_->[1]/SE.xlsx -desc rMATS_SE".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$_->[0]_vs_$_->[1]/RI.txt -o $opts{'o'}/$_->[0]_vs_$_->[1]/RI.xlsx -desc rMATS_RI".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$_->[0]_vs_$_->[1]/MXE.txt -o $opts{'o'}/$_->[0]_vs_$_->[1]/MXE.xlsx -desc rMATS_MXE"	        	
				} @contrast;

				$self->commandController(\@commands, submit=>1, cmdName=>"rMatsResults");

			}else{
=cut
				my @commands = map {
					"perl $SCRIPT_PATH->{'Structure-rMatsForDiffAS'}".
						" -case ".join(",", map { $bam{$_} } @{$group{$_->[1]}} ). 
						" -control ".join(",", map { $bam{$_} } @{$group{$_->[0]}} ).
						" -gtf $opts{'gtf'}".
						" -l $opts{'l'}".
						" -libType $opts{'libType'}".
						" -o $opts{'o'}/$_->[0]_vs_$_->[1]".
					" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$_->[0]_vs_$_->[1]/A3SS.txt -o $opts{'o'}/$_->[0]_vs_$_->[1]/A3SS.xlsx -desc rMATS_A3SS".
					" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$_->[0]_vs_$_->[1]/A5SS.txt -o $opts{'o'}/$_->[0]_vs_$_->[1]/A5SS.xlsx -desc rMATS_A5SS".
					" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$_->[0]_vs_$_->[1]/SE.txt -o $opts{'o'}/$_->[0]_vs_$_->[1]/SE.xlsx -desc rMATS_SE".
					" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$_->[0]_vs_$_->[1]/RI.txt -o $opts{'o'}/$_->[0]_vs_$_->[1]/RI.xlsx -desc rMATS_RI".
					" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$_->[0]_vs_$_->[1]/MXE.txt -o $opts{'o'}/$_->[0]_vs_$_->[1]/MXE.xlsx -desc rMATS_MXE"	        	
				} @contrast;

				$self->commandController(\@commands, submit=>1);
			#}
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @contrast = $opts{'contrast'} ? readContrast($opts{'contrast'}) : createContrast($opts{'group'}) ;
			return {
				rm => {
					file => [ 
						"$opts{'o'}/A3SS.xlsx",
						"$opts{'o'}/A5SS.xlsx",
						"$opts{'o'}/MXE.xlsx",
						"$opts{'o'}/RI.xlsx",
						"$opts{'o'}/SE.xlsx",
					],
					dir => [ "$opts{'o'}/rMats" ]
				},
				zip => {
					file => [ 
						"$opts{'o'}/A3SS.txt",
						 "$opts{'o'}/A5SS.txt",
						 "$opts{'o'}/MXE.txt",
						 "$opts{'o'}/RI.txt",
						 "$opts{'o'}/SE.txt",
					]
				}
			};
		}
	},

};

=pod
	"AS" => {
		opts => {
			loci => {help_text => "query.fasta", type=>"file", required=>1},
			gtf => {help_text => "NR/table", type=>"file", required=>1},
			o=> {help_text => "outdir", type=>"dir", default => "."},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			mkdir $opts{'o'} unless -d $opts{'o'};

			my $command;
			my @no_tmap= grep { ! -f "$out_dir/07_Structure/Transcript/gffcmp.$_.gtf.tmap" } @samples;
		    unless(@no_tmap){
				mkdir "$out_dir/07_Structure/AS/" unless -d "$out_dir/07_Structure/AS/";
				open AS_CFG,">$out_dir/07_Structure/AS/AS_cfg";
				map { print AS_CFG join("\t",$_,"$out_dir/07_Structure/Transcript/$_.gtf","$out_dir/07_Structure/Transcript/gffcmp.$_.gtf.tmap"),"\n" } @samples;
				close AS_CFG;
		                $command ="perl $SCRIPT_PATH->{'Structure-Structure_main'} -AS_cfg $out_dir/07_Structure/AS/AS_cfg -o $out_dir/07_Structure -log $out_dir/07_Structure/LOG/AS.log -item_id $item_id -gtf $db_cfg{'GTF'} -hrds $db_cfg{'hrds'} -AS";
		        }else{
		        	$command ="perl $SCRIPT_PATH->{'Structure-Structure_main'} ".join(" ",map { "$_:$bam{$_}" } @samples)." -o $out_dir/07_Structure -log $out_dir/07_Structure/LOG/AS.log -item_id $item_id -gtf $db_cfg{'GTF'} -hrds $db_cfg{'hrds'} -AS";
			}
	        exec_command($command);

			$command="perl $SCRIPT_PATH->{'Structure-UTR_search'}".
									" -loci $opts{'loci'}". #$out_dir/07_Structure/Transcript/gffcmp.loci
									" -gtf $opts{'loci'}". #$db_cfg{'GTF'}
									" -o $opts{'o'}/UTR_result".
									" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/UTR_result -o $opts{'o'}/UTR_result.xlsx -desc UTR";
			execCommand($command, cmdName=>"$opts{'item_id'}.UTR");
		},
	},
=cut
1;
