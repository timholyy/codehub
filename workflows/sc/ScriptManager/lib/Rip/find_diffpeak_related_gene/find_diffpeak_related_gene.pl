#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use ScriptManager;

my ($peakAnno,$diff,$locus_gene,$nearest_gene,$col);
GetOptions(
        "help|h" =>\&USAGE,
        "nearest_gene:s"=>\$nearest_gene,
	"locus_gene:s"=>\$locus_gene,
        "peakAnno:s"=>\$peakAnno,
	"diff:s"=>\$diff,
	"col:i"=>\$col,
);
&USAGE unless ($peakAnno && $diff && $col && ($nearest_gene or $locus_gene));

my %nearest;
my %locus;
open ANNO, $peakAnno or die $!;
while(<ANNO>){
	next if /^ID/;
	chomp;
	my @c=split /\t/;
	if($c[4]=~/Exon/ or $c[4]=~/Intron/){
		my ($gene) =$c[4]=~/\/(\S+),/;
		$locus{$c[0]}=$gene;
	}
	$nearest{$c[0]}=$c[5];
}
close ANNO;

open DIFF,$diff or die $!;
open NEAREST,">$nearest_gene" if $nearest_gene;
open LOCUS,">$locus_gene" if $locus_gene;
while(<DIFF>){
	next if(/^#/);
	chomp;
	my @c=split /\t/;
	if((grep {$c[$_]} (8..$#c))==1 && $c[$col] ){
		print NEAREST $nearest{$c[$col]}."\n" if $nearest{$c[$col]} && $nearest_gene;
		print LOCUS $locus{$c[$col]}."\n" if $locus{$c[$col]} && $locus_gene;
	}
}
close NEAREST if $nearest_gene;
close LOCUS if $locus_gene;
close DIFF;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -peakAnno sample.peakAnno.txt -locus_gene locus_gene_annotation.txt -nearest_gene nearest_gene_annotation.txt -diff diff_peaks.txt -col 8
Options:
        -peakAnno <file>	sample.peakAnno.txt
        -locus_gene <file>	output of peak locus gene annotation,optional
	-nearest_gene <file>	output of peak nearest gene annotation,optional
	-diff <file>		diff_peaks.txt
	-col <int>		column number of specified sample with peak name in diff_peaks.txt,start from 8
        -h|help help

USAGE
        print$usage;
        exit;
}
