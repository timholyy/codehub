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
my ($dIn,$fOut);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$dIn,
				"o:s"=>\$fOut,
				) or &USAGE;
&USAGE unless ($dIn and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my @files=`find $dIn -name '*.bedtools.res'`;
my %summary;
foreach my $file(@files){
    chomp $file;
    my ($sample)=$file=~/[^\/]+\/([^\/]+).bedtools.res$/;
    open IN,$file or die $!;
    my @lines;
    while(<IN>){
        chomp $_;
        @lines=split "\t",$_;
        if ($lines[0] eq "genome"){
            $summary{$sample}{'bases'}+=$lines[1]*$lines[2];
            if ($lines[1] == 0){
                $summary{$sample}{'covered_base'}=$lines[3]-$lines[2];
                $summary{$sample}{'coverage'}=sprintf("%.2f",100-100*$lines[4]);
            }
        }
    }
    close IN;
    $summary{$sample}{"depth"}=sprintf("%.2f",$summary{$sample}{'bases'}/$lines[3]);
}

open OUT,">$fOut";
print OUT join("\t","sample","coverage","depth"),"\n";
foreach my $sample (sort keys %summary){
    print OUT join("\t",$sample,map{$summary{$sample}{$_}}("coverage","depth")),"\n";
}
close OUT;









# ------------------------------------------------------------------
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-i <dir>	sample coverage result,forced

		-o <file>	out file,forced


		-h		help

USAGE
	print $usage;
	exit;
}
