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
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($infile,$only,$change,$outdir,$insert_size,$platform,$mode,$basenum,$support,$type);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
				"only"=>\$only,
				"c:s"=>\$change,
				"s:s"=>\$insert_size,
				"p:s"=>\$platform,
				"m:s"=>\$mode,
				"b:s"=>\$basenum,
				"n:s"=>\$support,
				"t:s"=>\$type,
				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless (((!$only && @ARGV) || $only));
#######################################################################################
#Main
#######################################################################################

#Sample	Lib. Name	Lib. Insert Size	Sequencing Platform	Sequencing Mode

$infile||="lib";
$basenum||="6G";
$insert_size||=380;
$platform||="Illumina";
$outdir||=".";
$type||="y";
$type=$type eq "y" ? "有参考基因组" : 
		$type eq "n" ? "无参考基因组" : 
		$type eq "s" ? "small RNA" : $type;

my ($sale,$p_id,$a_id,$species)=@ARGV;

my $info="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/psn.info";
my %support;
if ($sale) {
	open (IN,"$info") or die $!;
	while (<IN>) {
		chomp;
		my ($sale_name,$support_name)=(split/\t/)[0,1];
		$support{$sale_name}=$support_name;
	}
}


if (!$mode || $mode eq "PE150") {
	$mode="Paired-end,2*150bp";
}elsif ($mode eq "PE250") {
	$mode="Paired-end,2*250bp";
}else{
	print "\nCheck insert size\n";
	exit;
}

my %hash;
if ($change) {
	open (IN,"$change") or die $!;
	while (<IN>) {
		chomp;
		my ($sample,$change_name)=(split/\t/)[0,1];
		$hash{$sample}=$change_name;
	}
}

my @info;
open (IN,"$infile") or die $!;
while (<IN>) {
	chomp;
	next if (/^$/);
	next if (/\s+$/);
	my $id=$_;
	chomp (my $lane=<IN>);
	chomp (my $psn=<IN>);
	chomp (my $sample=<IN>);
	chomp (my $library=<IN>);
	chomp (my $reads=<IN>);
	chomp (my $base=<IN>);

	if ($change) {
		if ($hash{$sample}) {
			$sample=$hash{$sample};
		}else{
			print $sample,"\n";
			next;
		}
	}
	my ($lib_num)=$library=~/(\d+)/;
#	print "$id\t$lane\t$psn\t$sample\t$library\t$reads\t$base\n";
	push @info,[$lib_num,$id,$lane,$psn,$sample,$library,$reads,$base];
}

#@info=sort {$$a[4] cmp $$b[4]} @info;
open (OUT,">$outdir/library_info.txt") or die $!;
print OUT "Sample\tLib. Name\tLib. Insert Size\tSequencing Platform\tSequencing Mode\n";
my %hash1;
my $sample_num=0;

for my $sample (@info) {
	next if ($hash1{$sample->[4]});
	$hash1{$sample->[4]}=1;
	$sample_num++;
	print OUT "$sample->[4]\t$sample->[5]\t$insert_size"."bp"."\t$platform\t$mode\n";
}


my ($sec,$min,$hour,$mday,$mon,$year,$wday,$yday,$isdst) = localtime();
my $time_now=sprintf("%d年%d月%d日",$year+1900,$mon+1,$mday);
my %tecnology=(
			"q"=>"乔慧莹（025-58185653-823，qiaohy\@personalbio.cn）",
			"z"=>"张学栋（025-58185653-831，zhangxd\@personalbio.cn）",
			"h"=>"贺静澜（025-58185653-820，hejl\@personalbio.cn）",
			"d"=>"杜亚军（025-58185663-820，duyj\@personalbio.cn）",
			"s"=>"尚征（025-58185663-819，shangz\@personalbio.cn）");

open (OUT,">$outdir/project_info.txt") or die $!;
my $support_str;
if ($sale) {
	$support_str=$support ? $tecnology{$support} : $tecnology{$support{$sale}};
}else{
	$support_str="-";
}
$p_id||="-";
$a_id||="-";
$species||="-";

print OUT "项目编号\t$p_id\n"
			."开题单号\t$a_id\n"
			."项目类型\t$type\转录组测序\n"
			."物种名\t$species\n"
			."样本形式\t原样\n"
			."样本数目\t$sample_num\n"
			."测序平台\t$platform\n"
			."数据量\t$basenum/样本\n"
			."分析项目\t标准生物信息分析\n"
			."分析者工号\tPN120191443\n"
			."完成日期\t$time_now\n"
			."技术支持\t$support_str\n";

#乔慧莹（025-58185653-823，qiaohy@personalbio.cn）
#程弯弯（025-5818566666663-817，chengww@personalbio.cn）
#贺静澜（025-58185653-820，hejl@personalbio.cn）
#张学栋（025-58185663-831，zhangxd@personalbio.cn）
#尚征（025-58185663-819，shangz@personalbio.cn）
#晋颖颖（025-58185663-817，jinyy@personalbio.cn）
#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}

################################################################################################################


sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	20191008
Author:		zhangxq\@personalbio.cn
 Description:	
       Usage:  perl $0 -i lib -c sample -t y -o . sale p_id a_id
		Options:
		-i <input>	input file,default lib,
		-only <input>	for filter only,
		-c <input>	change name info,
		-s <input>	insert size, default 380,
		-p <input>	sequence platform, default Illumina,
		-m <input>	sequence mode, default PE150,
		-b <input>	sequene base number,default 6G,
		-t <type>	y for ref,n for denovo,s for small RNA,before at "转录组测序"，
		-o <output>	output dir,default .
		-h		help

USAGE
	print $usage;
	exit;
}
