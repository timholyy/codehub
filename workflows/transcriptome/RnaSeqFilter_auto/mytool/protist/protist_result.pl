#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use Cwd;
use Cwd 'abs_path';
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname fileparse);
use threads;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($indir,$anno,$outdir);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$indir,
				"a:s"=>\$anno,
#				"i:s"=>\$indir,
#				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($indir);
#######################################################################################
#Main
#######################################################################################
`perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/DE/DEG_stat/DEG_stat.pl -o $indir/ $indir/DESeq/ReadCount.*.DESeq.DE_results`;
my @pairs=glob "$indir/DESeq_Results/ReadCount.*.DESeq.DE_results*";
push @pairs,glob "$indir/DESeq/ReadCount.*.DESeq.DE_results";

for my $pair (@pairs) {
	my $basename=basename $pair;
	my ($g1,$g2)=$basename=~/\.(.*?)_vs_(.*?)\.DESeq/;
	my $filename;
	if ($pair=~/results\./) {
		my ($type)=$basename=~/results.(.*)/;
		$filename="$g1\_vs_$g2.DESeq.$type";
	}else{
		$filename="$g1\_vs_$g2.DESeq";
	}
	`perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Annotation/add_Annotation/add_Annotation.pl -i $pair -a $anno -o $indir/DESeq_Results/$filename.xls`;
	`perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/write_excel.pl -i $indir/DESeq_Results/$filename.xls -o $indir/DESeq_Results/$filename.xlsx`;
	`cp $indir/DESeq_Results/$filename.xlsx $indir/DESeq/$filename.xlsx`;
}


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
       Usage:
		Options:
		-i <input>	input indir,
		-a <anno>
		-h		help

USAGE
	print $usage;
	exit;
}
