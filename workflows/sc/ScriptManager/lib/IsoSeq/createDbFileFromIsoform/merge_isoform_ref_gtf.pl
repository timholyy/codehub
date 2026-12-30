#!/usr/bin/perl -w
use strict;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use Data::Dumper;
use lib '/home/R03/bin/package';
use Template;
use JSON;
use IniHash;

my ($matchAnnot,$gtf,$ref,$out);
GetOptions(
        "help|h" =>\&USAGE,
	"matchAnnot:s"=>\$matchAnnot,
	"gtf=s"=>\$gtf,
	"ref=s"=>\$ref,
        "out=s"=>\$out,
);
&USAGE unless ($gtf && $out);

open REF,$ref or die $!;
my %ref;
while(<REF>){
        chomp;
	next if /^#/;
        my @c=split /\t/;
	next if $c[2] eq "gene";
	my ($gene_id)=$c[8]=~/gene_id \"(\S+)\";/;
	my ($trans_id)=$c[8]=~/transcript_id \"(\S+)\";/;
	$ref{$gene_id}{$trans_id}.=$_."\n";
}

open GTF,$gtf or die $!;
my %gtf;
while(<GTF>){
        chomp;
        my @c=split /\t/;
        my ($trans_id)=$c[8]=~/transcript_id \"(\S+)\";/;
        $gtf{$trans_id}.=$_."\n";
}

open MA,$matchAnnot or die $!;
while(<MA>){
	chomp;
	next if /^Isoform/;
	my @c=split /\t/;
	if($c[7]==4 or $c[7]==5){
		delete $gtf{$c[0]};
	}else{
		$gtf{$c[0]}=~s/gene_id \"\S+\";/gene_id \"$c[2]\";/g;
		$ref{$c[2]}{$c[0]}=$gtf{$c[0]};
		delete $gtf{$c[0]};
	}
}
close MA;

open OUT,">$out";
foreach my $gene(keys %ref){
	my ($chr,$start,$end,$strand);
	foreach my $trans (keys %{$ref{$gene}}){
		my $trans_line=(split /\n/, $ref{$gene}{$trans})[0];
		my @c=split /\t/,$trans_line;
		if(!$start || ($start && $c[3]<$start)){
			$start=$c[3];
		}
		if(!$end || ($end && $c[4]>$end)){
                        $end=$c[4];
                }
		$chr=$c[0];
		$strand=$c[6];
	}
	print OUT join("\t",$chr,"perl","gene",$start,$end,".",$strand,".",
			"gene_id \"$gene\"; "),"\n";
	map { print OUT $ref{$gene}{$_} } keys %{$ref{$gene}};
}

foreach my $gene (keys %gtf){
	my $trans_line=(split /\n/, $gtf{$gene})[0];
	my @c=split /\t/,$trans_line;
	print OUT join("\t",$c[0],"perl","gene",$c[3],$c[4],".",$c[6],".",
                        "gene_id \"$gene\"; "),"\n";
        print OUT $gtf{$gene};
}

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -matchAnnot matchAnnot_result -ref reference.gtf -gtf isoform.gtf -out merged.gtf
Description:merge reference.gtf and isoform.gtf
Options:
        -matchAnnot <file>	matchAnnot result, forced
        -ref <file>		reference.gtf, forced
        -gtf <file>		isoform.gtf,forced
        -o <file>		outfile, optional
        -h|help help
USAGE
        print$usage;
        exit;
}
