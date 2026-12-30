#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use ScriptManager;
use FindBin qw($Bin $Script);
use File::Basename;

my ($out);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out,
);
&USAGE unless (@ARGV && $out);

my %samples;
my @samples;
foreach my $argv (@ARGV){
        my ($sample,$bam)=split /:/,$argv;
        $samples{$sample}=$bam;
        push @samples,$sample;
}

open OUT,">$out";
print OUT "Sample\tClean Reads\tTotal Mapped\tProperly Paired\n";
foreach my $sample (@samples){
	my $flagstat=`samtools flagstat $samples{$sample}`;
	my @lines=split /\n/,$flagstat;
	my ($clean_reads)=$lines[0]=~/(\d+) \+ \d+ in total/;
	my ($total,$total_rate)=$lines[4]=~/(\d+) \+ \d+ mapped \((\S+)% : N\/A\)/;
	my ($proper,$proper_rate)=$lines[8]=~/(\d+) \+ \d+ properly paired \((\S+)% : N\/A\)/;
	print OUT join("\t",$sample,$clean_reads,$total."(".$total_rate."%)",$proper."(".$proper_rate."%)"),"\n";
}
close OUT;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -o outfile sampleA:sampleA.bam sampleB:sampleB.bam
Options:
        -o <file>	outfile, forced
        -h|help help

USAGE
        print$usage;
        exit;
}
