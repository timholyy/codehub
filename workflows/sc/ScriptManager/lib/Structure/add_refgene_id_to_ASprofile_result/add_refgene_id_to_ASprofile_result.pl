#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
my $BEGIN_TIME=time();

my ($AS,$gtf,$out);
GetOptions(
        "help|h" =>\&USAGE,
        "o=s"=>\$out,
        "AS=s"=>\$AS,
        "gtf=s"=>\$gtf,
);
&USAGE unless ($gtf && $AS);

open GTF,$gtf or die $!;
my %ref;
while(<GTF>){
	chomp;
	next if /^#/;
	my @c=split /\t/;
	if($c[2] eq "transcript" && $c[8]=~/ref_gene_id/){
		my ($gene_id)=$c[8]=~/gene_id \"(\S+)\";/;
		my ($ref_id)=$c[8]=~/ref_gene_id \"(\S+)\";/;
		my ($ref_name)=$c[8]=~/ref_gene_name \"(\S+)\";/;
		$ref{$gene_id}{"ref_id"}=$ref_id;
		$ref{$gene_id}{"ref_name"}=$ref_name;
	}
}
close GTF;

open AS,$AS or die $!;
open OUT,">$out";
while(<AS>){
        chomp;
        if(/^event_id/){
		print OUT $_."\tref_id\tref_name\n";
		next;
	}
        my @c=split /\t/;
	print OUT join("\t",$_,$ref{$c[2]}{"ref_id"} || "-",$ref{$c[2]}{"ref_name"} || "-"),"\n";
}
close AS;
close OUT;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -gtf sample.gtf -AS sample.as.nr -o outfile
Options:
        -gtf <file>     sample.gtf, forced
        -AS <file>      ASprofile nr result, forced
        -o <file>	output file, forced
        -h|help help

USAGE
        print$usage;
        exit;
}
