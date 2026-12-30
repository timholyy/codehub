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

my ($indir,$vennlist,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"v:s"=>\$vennlist,
				"i:s"=>\$indir,
				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($indir);
#######################################################################################
#Main
#######################################################################################


open (IN,"$vennlist") or die $!;
while (<IN>) {
	chomp;
	my @list=split/,/;
	my $venn_string=join("__",@list);
	my %venn;
	for my $pair (@list) {
		open (DIFF,"$indir/$pair/$pair.diffpeak.txt") or die $!;
		while (<DIFF>) {
			chomp;
			next unless (/^Merged/);
			my @info=split/\t/;
			next unless ($info[7]==1);
			$venn{$info[0]}{$pair}=$info[0];
		}
	}
	open (OUT,">$outdir/$venn_string.venn.txt") or die $!;
	print OUT join("\t",@list)."\n";
	for my $peak (sort {$a cmp $b} keys %venn) {
		print OUT join("\t",map {$venn{$peak}{$_}||=""} @list)."\n";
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
