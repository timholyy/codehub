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


# GetOptions

my ($infile,$infile1,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
				"v:s"=>\$infile1,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################
my @sample;
my @contrast;

open (IN,"$infile") or die $!;
while (<IN>) {
	if (/samples=(.*)/) {
		$1=~s/\s+//g;
		push @sample,$1;
	}
	if (/mRNAContrast=(.*),(.*)/) {
		$1=~s/\s+//g;
		$2=~s/\s+//g;
		push @contrast,"$1\_vs_$2";
	}
	if (/^fastq,(.*?),/) {
		push @sample,$1;
	}
	if (/^contract,(.*?),(.*)/) {
		$1=~s/\s+//g;
		$2=~s/\s+//g;
		push @contrast,"$1\_vs_$2";
	}
}

open (IN,"$infile1") or die $!;
open (OUT,">$outfile") or die $!;
while (<IN>) {
	chomp;
	if (/samples=/) {
		print OUT "samples=".join(",",@sample)."\n";
	}elsif (/mRNA_de_pairs=/) {
		print OUT "mRNA_de_pairs=".join(",",@contrast)."\n";
	}elsif (/^de_pairs=/) {
		print OUT "de_pairs=".join(",",@contrast)."\n";
	}elsif (/RNASeq_samples=/) {
		print OUT "RNASeq_samples=".join(",",@sample)."\n";
	}else{
		print OUT "$_\n";
	}
}




#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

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
		-i <input>	input file,
		-o <output>	output file,
		-h		help

USAGE
	print $usage;
	exit;
}
