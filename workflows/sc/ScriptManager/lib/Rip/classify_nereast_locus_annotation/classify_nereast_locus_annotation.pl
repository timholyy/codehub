#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use ScriptManager;

my ($Annotation,$locus_anno,$nearest_anno);
GetOptions(
        "help|h" =>\&USAGE,
        "nearest_anno:s"=>\$nearest_anno,
	"locus_anno:s"=>\$locus_anno,
        "Annotation:s"=>\$Annotation,
) ;
&USAGE unless (@ARGV && $Annotation && ($nearest_anno or $locus_anno));

my %nearest;
my %locus;
foreach my $peakAnno (@ARGV){
	open PEAK, $peakAnno or die $!;
	while(<PEAK>){
		next if /^ID/;
		chomp;
		my @c=split /\t/;
		if($c[4]=~/Exon/ or $c[4]=~/Intron/){
			my ($gene) =$c[4]=~/\/(\S+),/;
			$locus{$gene}=1;
		}
		$nearest{$c[5]}=1 if $c[5];
	}
	close PEAK;
}

open ANNO,$Annotation or die $!;
open NEAREST,">$nearest_anno" if $nearest_anno;
open LOCUS,">$locus_anno" if $locus_anno;
while(<ANNO>){
	if(/Gene ID/){
		print NEAREST $_ if $nearest_anno;
		print LOCUS $_ if $locus_anno;
		next;
	}
	chomp;
	my $gene=(split /\t/)[0];
	print NEAREST $_."\n" if $nearest{$gene} && $nearest_anno;
	print LOCUS $_."\n" if $locus{$gene} && $locus_anno;
}
close NEAREST if $nearest_anno;
close LOCUS if $locus_anno;
close ANNO;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -Annotation Annotation.txt sampleA.peakAnno.txt sampleB.peakAnno.txt -locus_anno locus_gene_annotation.txt -nearest_anno nearest_gene_annotation.txt
Options:
        -Annotation <file>	Annotation.txt
        -locus_anno <file>	output of peak locus gene annotation,optional
	-nearest_anno <file>	output of peak nearest gene annotation,optional
        -h|help help

USAGE
        print$usage;
        exit;
}
