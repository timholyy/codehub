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

my ($infile,@deglist,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
				"d:s{,}"=>\@deglist,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################
my $tag;
my $query;
my $ref;
my $match;

my %deg;
for my $file (@deglist) {
	open (IN,$file) or die $!;
	while (<IN>) {
		chomp;
		$deg{$_}=1;
	}
}


if ($infile=~/.gz/) {
	open (IN,"gunzip -dc $infile|") or die $!;
}else{
	open (IN,"$infile") or die $!;
}
open (OUT,">$outfile") or die $!;
while (<IN>) {
	chomp;
	if (/^\s+Query/) {
		$query=$_;
		$tag=1;
		next;
	}
	if (/^\s+Ref/) {
		$ref=$_;
		$tag=0;
	}
	if ($tag) {
		$match=$_;
	}
	if (/^>\w/) {
		my ($source,$target,$start)=(split/\t/,$_)[0,1,5];
		$source=~s/>//;
		if ($deg{$source} && $deg{$target}) {
			print OUT ">$source $target $start\n";
			print OUT "$query\n$match\n$ref\n";
		}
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
