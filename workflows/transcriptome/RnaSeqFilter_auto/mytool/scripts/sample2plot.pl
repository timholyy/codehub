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

my ($infile,$outfile,$outfile1);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
				"o1:s"=>\$outfile,
				"o2:s"=>\$outfile1,
				) or &USAGE;
&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################
open(IN,"$infile") or die $!;
open(OUT1,">$outfile") or die $!;
open(OUT2,">$outfile1") or die $!;

my %groups;

while (<IN>) {
	chomp;
	my ($group,$sample)=split/\t/;
	push @{$groups{$group}},$sample;
}

my $groupnum=scalar(keys %groups);
my $group_id=0;

print OUT1 "group\tsample\t".join("\t",sort {$a cmp $b} keys %groups)."\n";
print OUT2 "\t".join("\t",sort {$a cmp $b} keys %groups)."\n";

for my $group (sort {$a cmp $b} keys %groups) {
	my @fill=map {0} (1..$groupnum);
	$fill[$group_id]=1;
	map {print OUT1 "$group\t$_\t".join("\t",@fill)."\n";print OUT2 "$_\t".join("\t",@fill)."\n";} @{$groups{$group}};
	$group_id++;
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
