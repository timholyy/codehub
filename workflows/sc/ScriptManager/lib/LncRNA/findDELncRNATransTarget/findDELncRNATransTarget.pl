#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($trans, $out_dir, $log2FC, $Pval);
GetOptions(
	"help|h" =>\&USAGE,
	"o:s"=>\$out_dir,
	"trans:s"=>\$trans,
	"log2fc:s"=>\$log2FC,
	"pval:s"=>\$Pval,
);
&USAGE unless ($trans && @ARGV);
$log2FC||=1;
$Pval||=0.05;
$out_dir ||=".";
mkdir $out_dir unless(-d $out_dir);

my %target;
open TRANS, $trans or die $!;
while(<TRANS>){
		chomp;
		next if /lncRNATransID\t/;
		my @c = split /\t/;
		$target{$c[0]}{$c[1]}=1;
}
close TRANS;

foreach my $argv (@ARGV){
	open DE, $argv or die $!;
	my %deTarget;
	while(<DE>){
		chomp;
		next if /baseMean/;
		my ($id, $log2fc, $pval) = (split /\t/)[0,5,6];
		foreach my $gene_id2  (keys %{$target{$id}}){
		$deTarget{$gene_id2} = 1 if (abs($log2fc)> $log2FC and $pval < $Pval && $target{$id}{$gene_id2});
	}}
	my ($pair)=basename($argv)=~/\.(\S+_vs_\S+)\.\w+\.\w+/;
	open OUT,">$out_dir/$pair.DE_lncRNA_target_id";
	map { print OUT "$_\n" } keys %deTarget;
	close OUT;
}
#########################################
## sub USAGE
#########################################
sub USAGE{
		my $usage=<<"USAGE";
Description:Find target gene id of DE lncRNA
Usage:perl $0 -trans trans_target.xls [-o outdir] transcript_count.sampleA_vs_sampleB.lncRNA.DE_results transcript_count.sampleA_vs_sampleC.lncRNA.DE_results ...
Options:
		-trans <file>   trans_target.xls, forced
		-o <dir>        outdir, optional, default "./"
		-log2fc <num>   threthrold of log2foldchange to select DE lncRNA, must be positive number, optional ,default 1
		-pval <num>     threthrold of pvalue to select DE lncRNA,optional , default 0.05
		-h|help help
USAGE
		print$usage;
		exit;
}
