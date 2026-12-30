#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path);
use PerlPackage::Command_or_log::Command_or_log;
my $BEGIN_TIME=time();

my ($roi_cfg,$out_dir,$roi,$classify,$classify_cfg,$cluster,$cluster_cfg,$item_id, $cutbases, $log);

GetOptions(
        "help|?" =>\&USAGE,
        "roi_cfg:s"=>\$roi_cfg,
        "roi"=>\$roi,
        "classify"=>\$classify,
	"classify_cfg:s"=>\$classify_cfg,
        "cluster"=>\$cluster,
	"cluster_cfg:s"=>\$cluster_cfg,
        "o:s"=>\$out_dir,
	"item_id:s"=>\$item_id,
	"cutbases:s"=>\$cutbases,
        "log:s"=>\$log,
);
&USAGE if ($roi and !$roi_cfg and $cutbases);
&USAGE if (!$roi and !$classify and !$cluster);
$out_dir ||=".";
$item_id ||=GetTime();
mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);
mkdir $out_dir."/LOG" unless (-d $out_dir."/LOG");
init_sh_dir($out_dir."/LOG");
init_log($log) if $log;

my @samples;

if($roi){
	INFO("ROI begins.");
	mkdir "$out_dir/ROI" unless (-d "$out_dir/ROI");
	mkdir "$out_dir/ROI/merged_rawbam" unless (-d "$out_dir/ROI/merged_rawbam");
	
	#read config
	my %cfg=%{ &handle_roi_cfg };
	@samples = sort keys %cfg;
	close CFG;

	my @commands;
	my %result;
	foreach my $sample (@samples){
		my $command="$PATH_IN_ENV->{'samtools'} merge -f $out_dir/ROI/merged_rawbam/$sample.bam $cfg{$sample} -c && perl $SCRIPT_PATH->{'IsoSeq-cut_out_bam'} -i $out_dir/ROI/merged_rawbam/$sample.bam -o $out_dir/ROI/merged_rawbam/$sample.cut.bam -cutbases $cutbases && rm -rf $out_dir/ROI/$sample.ccs.bam && $PATH_IN_ENV->{'ccs'} $out_dir/ROI/merged_rawbam/$sample.cut.bam $out_dir/ROI/$sample.ccs.bam --reportFile $out_dir/ROI/$sample.ccs_report.txt --minLength 50 --maxLength 100000 --minPasses 1";
		push @commands,$command;
		$result{"$out_dir/ROI/$sample.ccs.bam"}=$command;
	}
	exec_command(\@commands,sh_name=>$item_id.".ROI",p=>8, q=>"Batch2");

	if(check_result_warn(\%result)){
		my @commands;
		foreach my $sample (@samples){
			my $command="perl $SCRIPT_PATH->{'IsoSeq-roi_summary'} $sample:$out_dir/ROI/$sample.ccs.bam -o $out_dir/ROI/";
			push @commands,$command;
		}
		exec_command(\@commands);
	}else{
		ERROR("Fail to run ccs!");
	}
	INFO("ROI done.\n\n");
}

if($classify){
	INFO("classify begins.");
	mkdir "$out_dir/Classify" unless (-d "$out_dir/Classify");
	my %cfg;
	if($classify_cfg){
		open CFG,$classify_cfg or die $!;
        	my @lines=<CFG>;
        	map{chomp; my @c=split /\t/;
                	$cfg{$c[0]} =abs_path($c[1])} @lines;
        	@samples = sort keys %cfg;
        	close CFG;	
	}else{
		map{ $cfg{$_} ="$out_dir/ROI/$_.ccs.bam"} @samples;
	}
	
	my @commands;
	my %result;
        foreach my $sample (@samples){
		mkdir "$out_dir/Classify/$sample" unless (-d "$out_dir/Classify/$sample");
		my $command="$PATH_IN_ENV->{'pbtranscript'} classify $cfg{$sample} $out_dir/Classify/$sample/$sample.draft.fasta --flnc=$out_dir/Classify/$sample/$sample.flnc.fasta --nfl=$out_dir/Classify/$sample/$sample.nfl.fasta -d $out_dir/Classify/$sample";
		push @commands,$command;
		$result{"$out_dir/Classify/$sample/$sample.flnc.fasta"}=$command;
	}
	exec_command(\@commands,sh_name=>$item_id.".classify",p=>8, q=>"Batch2");

	if(check_result_warn(\%result)){
                my @commands;
                foreach my $sample (@samples){
                        my $command="Rscript $SCRIPT_PATH->{'IsoSeq-classify_stat'} $out_dir/Classify/$sample/$sample.draft.classify_summary.txt $out_dir/Classify/$sample/";
                        push @commands,$command;
                }
                exec_command(\@commands,sh_name=>$item_id.".classify");
        }else{
                ERROR("Fail to run classify!");
        }
        INFO("classify done.\n\n");
}

if($cluster){
	INFO("cluster begins.");
	mkdir "$out_dir/Cluster" unless (-d "$out_dir/Cluster");
	
	my %cfg;
        if($cluster_cfg){
                open CFG,$cluster_cfg or die $!;
                my @lines=<CFG>;
                map{chomp; my @c=split /\t/;
                        $cfg{$c[0]}{"rawdata"}=abs_path($c[1]);
			$cfg{$c[0]}{"ccs"}=abs_path($c[2]);
			$cfg{$c[0]}{"flnc"}=abs_path($c[3]);
			$cfg{$c[0]}{"nfl"}=abs_path($c[4]) } @lines;
                @samples = sort keys %cfg;
                close CFG;
        }else{
                map{ $cfg{$_}{"rawdata"} ="$out_dir/ROI/merged_rawbam/$_.bam";
			$cfg{$_}{"ccs"}="$out_dir/ROI/$_.ccs.bam";
                        $cfg{$_}{"flnc"}="$out_dir/Classify/$_/$_.flnc.fasta";
                        $cfg{$_}{"nfl"}="$out_dir/Classify/$_/$_.nfl.fasta";} @samples;
        }

	my @commands;
	my %result;
	foreach my $sample (@samples){
                mkdir $out_dir."/Cluster/".$sample unless (-d $out_dir."/Cluster/".$sample);
		my $command="ls $cfg{$sample}{'rawdata'} > $out_dir/Cluster/$sample.rawdata.fofn && $PATH_IN_ENV->{'pbindex'} $cfg{$sample}{'rawdata'} && $PATH_IN_ENV->{'pbtranscript'} cluster $cfg{$sample}{'flnc'} $out_dir/Cluster/$sample/$sample.consensus.fa --nfl_fa $cfg{$sample}{'nfl'} -d $out_dir/Cluster/$sample --ccs_fofn $cfg{$sample}{'ccs'} --bas_fofn $out_dir/Cluster/$sample.rawdata.fofn --quiver";
                push @commands,$command;
		$result{"$out_dir/Cluster/$sample/all_quivered_hq.100_30_0.99.fasta"}=$command;
        }
        exec_command(\@commands,sh_name=>$item_id.".cluster",p=>8, q=>"Batch2");

	if(check_result_warn(\%result)){
                my @commands;
                foreach my $sample (@samples){
                        my $command="cat $out_dir/Cluster/$sample/all*fasta | awk 'BEGIN{count=1} {if(/>/){split(\$1,a,'/');print '>$sample\_'count'/'a[2]'/'a[3]; count++}else{print \$0}}' > $out_dir/Cluster/$sample/cluster.fasta && perl $SCRIPT_PATH->{'IsoSeq-fasta_length_stat'} -i $out_dir/Cluster/$sample/cluster.fasta -o $out_dir/Cluster/$sample";
                        push @commands,$command;
                }
                exec_command(\@commands);
        }
        INFO("cluster done.\n\n");
}

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
INFO("Done. Total elapsed time : ",time()-$BEGIN_TIME,"s\n");
################################################
###USAGE
################################################
sub handle_roi_cfg {
	open CFG,$roi_cfg or die $!;
        my %cfg;
        my @commands;
        while(<CFG>){
                chomp;
                next if /^$/;
                my @c=split /\t/;
                if($c[1]=~/bax.h5$/){
                        map { my $bax=$c[1]; $bax=~s/\*/$_/;
                                ERROR("$bax isn't a file!") if ! -f $bax } (1,2,3);
                        my $prefix=basename($c[1]);
                        $prefix=~s/\.\*\.bax\.h5$//;
                        unless (-f "$out_dir/ROI/bax2bam/$prefix.subreads.bam"){
                                my $command="$PATH_IN_ENV->{'bax2bam'} $c[1] -o $out_dir/ROI/bax2bam/$prefix --pulsefeatures=IPD,PulseWidth";
                                push @commands,$command;
                        }
                        $cfg{$c[0]} .="$out_dir/ROI/bax2bam/$prefix.subreads.bam ";
                }elsif($c[1]=~/bam$/){
                        ERROR("$c[1] isn't a file!") if ! -f $c[1];
                        $cfg{$c[0]} .=abs_path($c[1])." ";
                }else{
                        ERROR("$c[1] isn't a bax.h5 or a bam file!");
                }
        }
        if(@commands){
                mkdir "$out_dir/ROI/bax2bam" unless (-d "$out_dir/ROI/bax2bam");
                exec_command(\@commands,sh_name=>$item_id.".bax2bam");
        }
	return \%cfg;
}

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -roi_cfg config -roi -classify -cluster -o outputdir -log log.txt -item_id R2017XXXX -classify_cfg classify_cfg -cluster_cfg classify_cfg
Options:
        -o <dir>        output directory, optional, default "./"
	-roi_cfg <file>	config file, 2 columns,each for "sample","rawdata bam path", if -roi is used, -roi_cfg must be given
        -log <file>     print log to a log file,optional
        -item_id        specify item id for pbs job id,optional,default submit time
        -h|help         help
        -roi		use this parameter to get reads of insert,optional
	-cutbases <int> bases, unit G(1000,000,000), if -roi is used, -cutbases must be given
        -classify       use this parameter to classify ROI,optional
	-classify_cfg	config file, 2 columns,each for "sample","ccs.bam path",use this parameter specify essential file path instead of default path
        -cluster        use this parameter to cluster ROI,optional
	-cluster_cfg    config file, 5 columns,each for "sample","merged rawdata bam path","ccs.bam path","flnc.fasta path","nfl.fasta path",use this parameter specify files file instead of default path
lt path

USAGE
        print $usage;
        exit;
}

