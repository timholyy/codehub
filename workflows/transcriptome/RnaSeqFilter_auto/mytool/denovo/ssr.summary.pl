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

open IN,"$infile" or die $!;
open OUT,">SSR_summary.txt";
while(<IN>){
        chomp;
        if(/Unit size\tNumber of SSRs/){
                my @lines=map {my $line=<IN>;$line }(1..6);
                chomp @lines;
                my $total;
                map { $total+=(split /\t/)[1] } @lines;
                print OUT "SSR Type\tSSR No.\tSSR (%)\n";
                map { my ($type,$number)=split /\t/;
                        print OUT join("\t",$type,$number, (sprintf "%.2f",$number/$total*100)."%"),"\n" } @lines;
                last;
        }
}
close IN;
close OUT;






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
