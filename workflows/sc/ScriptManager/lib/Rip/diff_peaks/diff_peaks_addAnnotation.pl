#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;

my ($infile,$gtf,$out_dir);
GetOptions(
		"help|h" =>\&USAGE,
		"o=s"=>\$out_dir,
		"i=s"=>\$infile,
		"gtf=s"=>\$gtf,
);

&USAGE unless ($infile);
$out_dir||=".";
mkdir $out_dir unless(-d $out_dir);

#peaks Annotation
my %samples;
my @samples;
foreach my $argv (@ARGV){
        my ($sample,$peak_anno)=split /:/,$argv;
        $samples{$sample}=$peak_anno;
        push @samples,$sample;
}


##get geneID and geneName from GTF
my %id_name;
my $gene;
my $name;
open GTF, $gtf or die $!;
#open GTF,"/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/genome/Human_38.98/Annotation/Annotation.xls" or die $!;
while (<GTF>) {
	chomp;
	next if(/^#/);
	my @b=split /\t/;
	if ($b[2] eq "gene") {
		($gene)=$_=~/gene_id \"([^;]+)\"/;
		($name)=$_=~/gene_name \"([^;]+)\"/;
		if ($name) {
			$id_name{$gene}=$gene."/".$name; 
		}else {
			$id_name{$gene}=$gene."/-";
		};
	}
}
close GTF;

#get locus and nearest gene info from peaksAnnotation file
my %peaksAnno;
my ($locus_gene, $nearest_gene);

foreach my $n (0..$#samples){
	my $annofile=$samples{$samples[$n]};
	open ANNO, $annofile or die $!;
	while (<ANNO>) {
		chomp;
		next if /^ID/;
		my @c=split /\t/;
		if($c[4]=~/Exon/ or $c[4]=~/Intron/){
			($locus_gene) =$c[4]=~/\/(\S+),/;
			$locus_gene=$id_name{$locus_gene} if $id_name{$locus_gene};
		}else {
			$locus_gene = "-";
		}
		$nearest_gene = $c[5];
		$nearest_gene=$id_name{$nearest_gene} if $id_name{$nearest_gene};
		$peaksAnno{$samples[$n]}{$c[0]}=$locus_gene."\t".$nearest_gene;
	}
}

#diff_peaks.txt
open F, $infile or die $!;
open R, ">$out_dir/diff_peaks_with_annotation.xls";
#open F, "diff_peaks.txt" or die $!;
#open R, ">diff_peaks_with_annotation.xls";
#print "$header";
my $colname=<F>;
chomp $colname;
$colname=~s/#name \(cmd.*\)/name/;
my @header=split /\t/, $colname;
splice(@header,6,1);
splice(@header,7,$#samples+1,@samples);
foreach my $i (0..$#samples) {
        push @header, $samples[$i].".Locus_Gene/Name";
		push @header, $samples[$i].".Nearest_Gene/Name";
}
print R join("\t",@header)."\n";


while (<F>) {
	next unless(/\S/);
	chomp;
	$_=~ s/\t$/\t-/;
	my @lines=split /\t/;
	splice(@lines,6,1);


	foreach my $n (0..$#samples){
		if($lines[$n+7] && $peaksAnno{$samples[$n]}{$lines[$n+7]}){
				push @lines, $peaksAnno{$samples[$n]}{$lines[$n+7]};
			}else{
				push @lines, "-\t-";
			}
	}
    print R join("\t",@lines)."\n";
}

sub USAGE{
	my $usage=<<"USAGE";

Usage:
	perl $0 -i <> -gtf <> sample1:sample1.peakAnno.txt sample2:sample2.peakAnno.txt sample3.peakAnno.txt [-o outdir]

Options:
	-i <file>			diff_peaks.txt
	-gtf <file>			GTF file
	-o <dir>			outdir, optional, default "./"
	-h|help help

USAGE
	print$usage;
	exit;
}
