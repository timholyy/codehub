#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($in,$gtf,$out_dir,$log2FC,$Pval);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "i:s"=>\$in,
	"g:s"=>\$gtf,
	"log2fc:s"=>\$log2FC,
        "pval:s"=>\$Pval,
);
&USAGE unless ($in && $gtf && @ARGV);
$log2FC||=1;
$Pval||=0.05;
$out_dir ||=".";
mkdir $out_dir unless(-d $out_dir);

my %gtf;
open GTF,$gtf or die $!;
while(<GTF>){
	chomp;
	my @c=split /\t/;
	if($c[2] eq "transcript"){
		my ($gene)=$c[8]=~/gene_id \"(\S+)\";/;
		my ($trans)=$c[8]=~/transcript_id \"(\S+)\";/;
		$gtf{$gene}.=$trans."\n";
	}
}

my %target;
open IN,$in or die $!;
while(<IN>){
	chomp;
	next if /LncRNA\t/;
	my @c=split /\t/;
	if($gtf{$c[0]}){
		map { $target{$_}{$c[1]}=1 } (split /\n/,$gtf{$c[0]});
	}
}
close IN;

foreach my $argv (@ARGV){
	open DE,$argv or die $!;
	my $pair=basename($argv);
        $pair=~s/transcript_count\.//;
        $pair=~s/\.lncRNA\.DE_results//;
	my %all_gene_id;
	open OUT,">$out_dir/$pair.DE_lncRNA_target_id";
	while(<DE>){
		chomp;
		next if /baseMean/;
                my ($id,$log2fc,$pval)=(split /\t/)[0,5,6];
		foreach my $gene_id2  (keys %{$target{$id}}){
		if ($all_gene_id{$gene_id2}){next}else{$all_gene_id{$gene_id2}=1};
                print OUT $gene_id2."\n" if(abs($log2fc)> $log2FC and $pval < $Pval && $target{$id}{$gene_id2});}
	}
	close OUT;
}
#########################################
## sub USAGE
#########################################
sub USAGE{
        my $usage=<<"USAGE";
Description:Find target gene id of DE lncRNA
Usage:perl $0 -i target_cis.xls -g lncRNA.gtf [-o outdir] transcript_count.sampleA_vs_sampleB.lncRNA.DE_results transcript_count.sampleA_vs_sampleC.lncRNA.DE_results ...
Options:
        -i <file>       target_cis.csv, forced
	-g <file>	lncRNA.gtf, forced
        -o <dir>        outdir, optional, default "./"
        -log2fc <num>   threthrold of log2foldchange to select DE lncRNA, must be positive number, optional ,default 1
        -pval <num>     threthrold of pvalue to select DE lncRNA,optional , default 0.05
        -h|help help
USAGE
        print$usage;
        exit;
}
