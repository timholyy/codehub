#!/usr/bin/perl -w
use strict;
use warnings;
use File::Basename qw(basename);
use FindBin qw($Bin $Script);
use Getopt::Long;
use ScriptManager;
my $BEGIN_TIME=time();

my ($d,$out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o=s"=>\$out_dir,
        "d=s"=>\$d
);
&USAGE unless (@ARGV);
$out_dir||=".";
$d||=100;
mkdir $out_dir unless(-d $out_dir);

my %samples;
my @samples;
foreach my $argv (@ARGV){
        my ($sample,$peak)=split /:/,$argv;
        $samples{$sample}=$peak;
        push @samples,$sample;
}

my $file=join(" ",map { $samples{$_} } @samples);
#`$PATH_IN_ENV->{"mergePeaks"} -d $d $file  > $out_dir/diff_peaks.txt`;
`mergePeaks -d $d $file > $out_dir/diff_peaks.txt`;

open DIFF,"$out_dir/diff_peaks.txt" or die $!;
open VENN,">$out_dir/venn.txt";
print VENN join("\t",@samples)."\n";
my $head=<DIFF>;
while(<DIFF>){
	chomp;
	my @lines=split /\t/;
	my $venn;
	my @uniq;
	foreach my $i (0..$#samples){
		if( $lines[$i+8]){
			$venn.= $lines[0]."\t";
			push @uniq,$i;
		}else{  $venn.= "\t";}
	}
	$venn=~ s/\t$/\n/;
	print VENN $venn;
}
close VENN;

if(@samples>1 and @samples<6){
	`Rscript $Bin/peaks_venn.r $out_dir/venn.txt $out_dir`;
}

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
##########################################
#### sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 sample1:sample1/peaks.txt sample2:sample2/peaks.txt sample3:sample3/peaks.txt [-d 100 -o outdir ]
Description:classify different peaks between samples and plot venn diagram
Options:
        -d <int>                distance of peaks overlap, optional, default 100
        -o <dir>                outdir, optional, default "./"
        -h|help help
USAGE
        print$usage;
        exit;
}
