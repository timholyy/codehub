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

my ($infile,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################
my %hash;
my $asm_id;
open (IN,"$infile");
while (<IN>) {
	chomp;
	my @list=split/\t/;
	if ($list[0] eq "gene") {
		if ($list[1] eq "protein_coding") {
			$hash{1}{"Protein"}=$list[-1];
		}
		elsif ($list[1] eq "pseudogene") {
			$hash{3}{"Pseudo"}=$list[-1];
		}
		elsif ($list[1] eq "tRNA") {
			$hash{2}{"tRNA"}=$list[-1];
		}
		else{
			$hash{4}{"Other"}+=$list[-1];
		}
	}
	$asm_id=$list[2];
}

my $gene;
open (OUT,">",$outfile);
print OUT "Assembly\tProtein\ttRNA\tPseudo\tOther\tGene\n";
print OUT "$asm_id";
for my $order (sort {$a<=>$b} keys %hash) {
	for my $type (keys %{$hash{$order}}) {
		print OUT "\t$hash{$order}{$type}";
		$gene+=$hash{$order}{$type};
	}
}
print OUT "\t$gene\n";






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
