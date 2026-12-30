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
my ($infile,@path,$outdir);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
				"p:s{,}"=>\@path,
				"o:s"=>\$outdir,
#				"i:s"=>\$indir,
#				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################
mkdir $outdir unless (-d $outdir);
$outdir=abs_path $outdir;
my $n=0;
open (IN,"$infile") or die $!;
open (OUT,">$outdir/venn.cmd") or die $!;
READ:while (<IN>) {
	chomp;
	my @list=split/;/;
	$n++;
	my @contrast=map {my ($s1,$s2)=split/,/;[$s1,$s2]} @list;
	my @command=map {
		my $file;
		for my $path (@path) {
			if (-f "$path/read_count.$_->[0]\_vs\_$_->[1].DESeq.DE_results") {
				$file="$path/read_count.$_->[0]\_vs\_$_->[1].DESeq.DE_results";
				last;
			}
		}
		if (!$file) {print "not find $_->[0]\_vs\_$_->[1]\n";next READ};
		$file
	} @contrast;
	my $str=join(" ",@command);
	my $outname=$_;
	$outname=~s/;/__/g;
	$outname=~s/,/_vs_/g;
print OUT "perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/DE/diff_gene_venn/diff_gene_venn.pl $str"
#	print OUT "perl diff_gene_venn.pl $str"
		." -o $outdir/$outname -log2FC 1 -Pval 0.05\n";
	print OUT "perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Tools/write_excel/write_excel.pl"
		." -i $outdir/$outname/diff_gene_of_all_groups.txt -o $outdir/$outname/diff_gene_of_all_groups.xlsx\n";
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
		-i <input>	input file,venn.list.eq 1,2;2,3
		-p <input>	input DE path,
		-o <output>	output file,
		-h		help

USAGE
	print $usage;
	exit;
}
