#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use Cwd;
use Cwd 'abs_path';
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads;
my $BEGIN_TIME=time();
my $version="1.0.0";
use lib "/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/AutoProcess/mRNA_lncRNA_auto/";
use ScriptManager;
use checkConfig;
use Command_or_log;

# GetOptions

my ($init,$run,$cfgdir,$cmd,$outdir);
GetOptions(
				"help|?" =>\&USAGE,
				"init"=>\$init,
				"run"=>\$run,
				"c:s"=>\$cfgdir,
				"cmd:s"=>\$cmd,
				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($init || $run);
#######################################################################################
#Main
#######################################################################################

$outdir||=".";
$outdir=abs_path($outdir);
mkdir $outdir unless (-d $outdir);
$cfgdir||="$outdir/config";
my $logdir = "$outdir/LOG/";
my $log= $cmd ? "" : "$logdir/run.log";
$cfgdir=abs_path($cfgdir);

my %cfg;
my @samples;

if ($init) {
	mkdir "$cfgdir" unless (-d "$cfgdir");
	`cp /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/pipline/RnaSeqFilter_auto/config.ini $cfgdir`;

	createProjectInfo(@ARGV);
}

if ($run) {

	mkdir "$outdir/LOG" unless -d "$outdir/LOG" || $cmd;
	mkdir $logdir unless -d $logdir || $cmd;
	unlink $cmd if $cmd;

	initLog($log);
	%cfg=check($cfgdir);
	my %rawfastq=%{$cfg{'rawfastq'}};
	@samples=@{$cfg{'samples'}};

	my $command;
	my @commands;
	if ($cfg{'AnalysisModules'}{'rawDataFilter'}) {
		if ($cfg{'Global'}{'type'} ne 'miRNA') {
			$command="perl $SCRIPT_PATH->{'RawdataQC-RNASeq_Filter'} "
				."-raw $cfgdir/raw_fastq.txt "
				."-clean $cfg{'ModuleParam'}{'rawbases'} "
				."-t $cfg{'ModuleParam'}{'rawDataFilterThread'} "
				."-o $outdir/Filter";
		}else{
			$command="python /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/pipline/RnaSeqFilter_auto/miRNASeqFilter.py "
				."-o $outdir/Filter "
				."-c $cfgdir/raw_fastq.txt "
				."-q $cfg{'ModuleParam'}{'quality'} "
				."-a $cfg{'ModuleParam'}{'adapter'} "
				."--min $cfg{'ModuleParam'}{'min'} "
				."--max $cfg{'ModuleParam'}{'max'} "
				."&& ".join(" && ",map { "Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/pipline/RnaSeqFilter_auto/sRNA_plot_length_distribution.R $outdir/Filter/$_.count $outdir/Filter/$_"} @samples);
		}

		`mkdir -p $outdir/Filter` unless (-d "$outdir/Filter" || $cmd);
		cmd2exe($command,$cfg{'Global'}{'item_id'}.'_rawDataFilter')
	}

	if ($cfg{'AnalysisModules'}{'FastQC'} && $cfg{'Global'}{'type'} ne 'miRNA') {
		$command="perl $SCRIPT_PATH->{'RawdataQC-run_fastqc'} "
			.join(" ",map {join(" ","$outdir/Filter/Raw_cutData/$_\_R1.fastq.gz","$outdir/Filter/Raw_cutData/$_\_R2.fastq.gz")} @samples)." "
			."-o $outdir/FastQC";

		`mkdir -p $outdir/FastQC` unless (-d "$outdir/FastQC"  || $cmd);
		cmd2exe($command,$cfg{'Global'}{'item_id'}.'_FastQC');
	}

	if ($cfg{'AnalysisModules'}{'report'}) {

		createDatainfo() unless ($cmd || $cfg{'Global'}{'type'} eq 'miRNA');
		createConfig() unless $cmd;

		my $report_src=$cfg{'Global'}{'type'} eq 'miRNA' ? "/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/pipline/RnaSeqFilter_auto/miRNASeq" : 
						$cfg{'Global'}{'type'} eq 'mRNA' ? "/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/pipline/RnaSeqFilter_auto/mRNASeq" : 
						$cfg{'Global'}{'type'} eq 'lncRNA' ? "/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/pipline/RnaSeqFilter_auto/lncRNASeq" : "";
		$command="perl $SCRIPT_PATH->{'report-report_common_handle'} "
			."-v $cfgdir/variable_cfg.ini "
			."-r $report_src "
			."-o $outdir/report";

		cmd2exe($command,$cfg{'Global'}{'item_id'}.'_report');
	}
}

sub createRawdata {
	my $command;
	mkdir "$outdir/rawdata" unless (-d "$outdir/rawdata");
	open(IN,"$cfgdir/raw_fastq.txt") or die $!;
	while (<IN>) {
		chomp;
		my @list=split/\t/;
		if ($list[2]=~/\.gz/) {
			$command.="cp $list[2] $outdir/rawdata/$list[0].fq.gz\n";
		}else{
			$command.="gzip -c $list[2] > $outdir/rawdata/$list[0].fq.gz\n";
		}
	}
	cmd2exe($command,$cfg{'Global'}{'item_id'}.'_createRawdata');
}


sub cmd2exe {
	if ($cmd) {
		printCommand($_[0],
		             out=>$cmd,
		             mode=>"a",
		             shScriptName=>$_[1]);
	}else{
		execCommand($_[0],
			        shScriptDir=>$logdir,
			        shScriptName=>$_[1],
			        submit=>1);
	}
}


sub createProjectInfo {
	my ($lib,$sale,$pid,$iid,@readpath)=@_;
	my $read=join(" ",@readpath);
	`mkdir $outdir/report_tmp` unless (-d "$outdir/report_tmp");
	my $command=<<"PRE";
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/make.library.info.pl -i $lib $sale $pid $iid -o $outdir/report_tmp
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/make_rawfilter.Config.pl -i $read -p lra -l $outdir/report_tmp/library_info.txt -o $outdir/config
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/merge.reads.pl -i $outdir/config/raw_fastq.txt -o $outdir/merge/

sh $outdir/merge/merge.sh
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/make_rawfilter.Config.pl -i $read $outdir/merge/ -p lra -l $outdir/report_tmp/library_info.txt -o $outdir/config
less -S $outdir/config/raw_fastq.txt |perl -lane '\@list=split;\$hash{\$list[0]}=\$_;END{for(sort {\$a cmp \$b} keys \%hash){print "\$hash{\$_}"}}'|less >$outdir/config/tmp
mv $outdir/config/tmp $outdir/config/raw_fastq.txt

PRE
	open (OUT,">$outdir/pre.sh");
	print OUT $command;
}

sub get_relative_path {
	my @target=split/\//,$outdir;
	my @workdir=split/\//,getcwd();

	my $relative_path;
	for (my $i=0;$i<@workdir ;$i++) {
		if (not defined $target[$i]) {
			$relative_path=join("/",map {'..'} @workdir[$i..$#workdir]);
			last;
		}else{
			if ($workdir[$i] ne $target[$i]) {
				$relative_path=join("/",(map {'..'} @workdir[$i..$#workdir]),@target[$i..$#target]);
				last;
			}else{
				if ($i==@workdir-1 && not defined $target[$i+1]) {
					$relative_path=".";
				}else{
					$relative_path=join("/",@target[$i+1..$#target]);
				}
			}
		}
	}
	return $relative_path;
}


sub createDatainfo {

	open RAWINFO,">$outdir/report_tmp/rawdata_info.txt";
	open CLEANINFO,">$outdir/report_tmp/cleandata_info.txt";

	foreach my $sample(@samples){
		if(-f "$outdir/Filter/Clean_cutData/$sample.summary"){
			my $rawinfo=`awk '{if(!/^Sample/){ print \$1"\\t"\$2"\\t"\$3"\\t"\$12"\\t"\$6"\\t"\$11"\\t"\$13}}' $outdir/Filter/Clean_cutData/$sample.summary`;
			print RAWINFO $rawinfo;
	
			my $cleaninfo=`awk '{if(!/^Sample/){print \$1"\\t"\$14"\\t"\$15"\\t"\$26"\\t"\$27}}' $outdir/Filter/Clean_cutData/$sample.summary`;
			print CLEANINFO $cleaninfo;
		}else{
			die "[ERROR] Can not find $outdir/Filter/Clean_cutData/$sample.summary!";
		}
	}
	close RAWINFO;
	close CLEANINFO;
}

sub createConfig {

	my $relative_path=get_relative_path();
	my $samples_string=join(",",@samples);
	my $var_ini;

	if ($cfg{'Global'}{'type'} eq 'miRNA') {
		$var_ini=<<"CONFIG";

[array]
samples=$samples_string


[variable]
miRNA_dir=$relative_path/Filter/
tmpdir=$relative_path/report_tmp/


CONFIG

	}else{
		$var_ini=<<"CONFIG";

[array]
samples=$samples_string


[variable]
FastQC_dir=$relative_path/FastQC
FilterSummary_dir=$relative_path/Filter/Clean_cutData/
tmpdir=$relative_path/report_tmp/


CONFIG
	}
	open(OUT,">","$cfgdir/variable_cfg.ini") or die $!;
	print OUT $var_ini;
	close OUT;
}

sub check {
	my $dir=shift;

	FATAL("$dir/config.ini: NO such file !") if ( !-f "$dir/config.ini");
	my %cfg=%{read_ini("$dir/config.ini")};
	my @samples=checkConfig::scalar2array($cfg{"Global"}{"samples"});
	$cfg{'samples'}=\@samples;
	my %rawfastq;

	if ($cfg{'AnalysisModules'}{'rawDataFilter'} && $cfg{'Global'}{'type'} ne 'miRNA') {
		FATAL("$dir/raw_fastq.txt: NO such file !") if ( !-f "$dir/raw_fastq.txt");
		%rawfastq=checkConfig::checkRawFastq(fastqFile => "$dir/raw_fastq.txt", samples => [@samples]);
		validateFile(map { $rawfastq{$_}{"R1"}, $rawfastq{$_}{"R2"} } @samples);
	}

	$cfg{'rawfastq'}=\%rawfastq;
	return %cfg;
}


################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	20191008
Author:		zhangxq\@personalbio.cn
 Description:	
       Usage:
		Options:
		-i -init <>	initialize and create config directory,
		-r -run <>	run pipline,
		-c <cfgdir>	input directory of config, include raw_fastq.txt, default "outdir/config",
		-cmd <cmd>	print command to cmd file
		-o <outdir>	output dir,default ".",
		-h		help

USAGE
	print $usage;
	exit;
}
