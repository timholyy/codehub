#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$dOut,$m);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"i:s"=>\$fIn,
				"m:s"=>\$m,
				) or &USAGE;
&USAGE unless ($fIn and $dOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$m||=2;
mkdir $dOut unless(-d $dOut);
open (IN,$fIn) or die $!;
$/="<Iteration>\n";
my @in=<IN>;
close IN;
my $file=join("",@in);
my ($header,$blastrs,$ender)=$file=~/^(.+?)(<Iteration>.+<\/Iteration>)(.+)/sm;

my @blast=$blastrs=~/(<Iteration>.+?<\/Iteration>)/smg;


#my $header=shift @blast;
#my $ender=pop @blast;

my $num=int(scalar(@blast) / $m ) + 1;
print $num,"\n";
for (my $i=0;$i < $m  ;$i++) {
	open OUT,">$dOut/$i.xml";
	my $end=($i+1)*$num-1;
	$end > $#blast ? $end=$#blast : $end=$end;
	print OUT join("",$header,@blast[$i*$num..$end],$ender);
}
close OUT;
#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################
# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-i <file>	input file,xxx format,forced
		-o <dir>	output file,optional
	    -m <int>
		-h		help

USAGE
	print $usage;
	exit;
}
