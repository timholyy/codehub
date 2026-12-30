#!/usr/bin/perl -w
use strict;
use warnings;

use ScriptManager;
use PerlPackage::gtf_parser::gtf_parser;

use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;
my $BEGIN_TIME=time();

my ($gtf, $out);
GetOptions(
	"help|?" =>\&USAGE,
	"gtf:s"=>\$gtf,
	"o:s"=>\$out,
);
&USAGE unless (@ARGV && $gtf && $out);

#record genes in gtf 
my $parser=PerlPackage::gtf_parser::gtf_parser->new(file=>$gtf);
my %genes;
while( my $gene=$parser->next_gene() ){
        $genes{$gene->{"attrs"}{"gene_id"}} = $gene->{"attrs"}{"gene_biotype"} || "protein_coding";
}


#stat genebiotype of gene 
my %stat;
my @samples;
foreach my $argv (@ARGV){
	my ($sample, $file) = split /:/, $argv;
	push @samples, $sample;

	open IN, $file or die $!;
	while(<IN>){
		chomp;
		my ($geneID, $readCount) = split /\t/;

		next unless $genes{$geneID};
		my $geneBiotype = $genes{$geneID};
		$stat{ $geneBiotype }{$sample} += $readCount;
	}
	close IN;
}

#print out stat
open OUT,">$out";
my @geneBiotype = keys %stat;
print OUT join("\t", "Sample", @geneBiotype ), "\n";
foreach my $sample (@samples){
        print OUT join("\t", $sample, map { $stat{$_}{$sample} || 0 } @geneBiotype ),"\n";
}
close OUT;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -gtf reference.gtf -o geneBiotype.stat.txt sampleA:sampleA.read_count sampleB:sampleB.read_count ...
Description:stat read count of each gene_biotype
Options:
        -gtf <file>     reference.gtf, forced
        -o <file>       output file, forced
        -h|help help

USAGE
        print$usage;
        exit;
}
