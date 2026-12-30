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
my (@indir,$lib,$pattern,$type,$modify,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s{,}"=>\@indir,
				"p:s"=>\$pattern,
				"l:s"=>\$lib,
				"t:s"=>\$type,
				"m:s"=>\$modify,
				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless (@indir);

$outdir||=".";
mkdir $outdir unless (-d "$outdir");
my %hash;
my %hash_modify;
$type||="mrna";

if ($modify) {
	open (IN,"$modify") or die $!;
	while (<IN>) {
		chomp;
		my ($sample,$modify_name)=(split/\t/)[0,-1];
		$hash_modify{$sample}=$modify_name;
	}
}

if ($lib) {

	open (IN,"$lib") or die $!;
	<IN>;
	while (<IN>) {
		chomp;
		my ($sample,$library,@def)=split/\t/;
		if (!$modify) {
			$hash{$library}=$sample;
		}elsif ($modify && $hash_modify{$sample}) {
			$hash{$library}=$hash_modify{$sample};
		}else{
			die print $sample,"\t",$library,"\n";
		}
	}
}


my @fqs;
for my $path (@indir) {
	$path=abs_path $path;
	my @fqgz=glob "$path/*.f*q.gz";
	my @fq=glob "$path/*.f*q";
	push @fqs,@fqgz,@fq;
}

open (OUT,">$outdir/raw_fastq.txt") or die $!;

@fqs=sort {$a cmp $b} @fqs;

if ($type=~/mrna/i) {
	for (my $i=0;$i<@fqs;$i+=2) {
		my $fq1_filename=basename $fqs[$i];
		my $fq2_filename=basename $fqs[$i+1];

		if ($lib) {
			my ($library1)=$fq1_filename=~/($pattern.*?)(_|-)/i;
			my ($library2)=$fq2_filename=~/($pattern.*?)(_|-)/i;

			if ($library1 eq $library2 && $hash{$library1}) {
				print OUT "$hash{$library1}\t$library1\t$fqs[$i]\t$fqs[$i+1]\n";
			}else{
				print "\nError: con't find sample of $library1\n";
			}
		}else{
			my ($sample)=$fq1_filename=~/(.*?)_clean_R\d/;
#			my ($sample)=$fq1_filename=~/(.*?)_S\d+_/;
			print OUT "$sample\t\t$fqs[$i]\t$fqs[$i+1]\n";
		}
	}
}

if ($type=~/mirna/i) {
	for (my $i=0;$i<@fqs;$i++) {
		my $fq1_filename=basename $fqs[$i];

		if ($lib) {
			my ($library1)=$fq1_filename=~/($pattern.*?)(_|-)/i;

			if ($library1 && $hash{$library1}) {
				print OUT "$hash{$library1}\t$fqs[$i]\n";
			}else{
				print "\nError: con't find sample of $library1\n";
			}
		}
	}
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
		-i <input>	input dir include fq.gz,
		-p <input>	input reads match pattern,
		-l <input>	input library info,
		-t <type>	miRNA for small rna seq,
		-m <input>	input modify sample name,
		-o <output>	output dir,defualt Filter/raw_fastq.txt
		-h		help

USAGE
	print $usage;
	exit;
}
