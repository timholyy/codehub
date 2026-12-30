#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use File::Basename qw(basename);
my $BEGIN_TIME=time();

my ($outdir, $log2FC, $Pval);
GetOptions(
	"help|?" =>\&USAGE,
	"log2FC:s"=>\$log2FC,
	"Pval:s"=>\$Pval,
	"o:s"=>\$outdir,
);
&USAGE unless (@ARGV);
$log2FC=1 if(!defined $log2FC);
$Pval||=0.05;
$outdir ||=".";
mkdir $outdir unless (-d $outdir);
mkdir "$outdir/DE_list" unless -d "$outdir/DE_list";
mkdir "$outdir/DESeq_Results" unless -d "$outdir/DESeq_Results";

my %summary;
foreach my $file (@ARGV) {
	my $basename =basename($file);
	my ($ctrl, $case)=$basename=~/\.(\S+)_vs_(\S+)\.\w+\.\w+/;
	#my $cmd="sed -i '1s/baseMeanA/baseMean_$ctrl/;1s/baseMeanB/baseMean_$case/;1s/foldChange/foldChange($case\\/$ctrl)/' $file" ;
	#`$cmd`;
	$summary{"$ctrl\t$case"}{"up"}=0;
	$summary{"$ctrl\t$case"}{"down"}=0;
	open FILE, $file or die $!;
	#open ALL, ">$outdir/$ctrl\_$case.all_DEG.list";
	open UP, ">$outdir/DESeq_Results/$basename.Up";
	open DOWN, ">$outdir/DESeq_Results/$basename.Down";
	open UP_LIST, ">$outdir/DE_list/$ctrl\_vs_$case.Up_list";
	open DOWN_LIST, ">$outdir/DE_list/$ctrl\_vs_$case.Down_list";

	while (<FILE>) {
		chomp;
		if(/^id/ && $.==1){
			print UP "$_\n";
			print DOWN "$_\n";
			next;
		}
		my ($geneID, $log2fc, $pval) = (split /\t/)[0, 5, 6];

		next if($pval eq "NA" || $pval>$Pval || $log2fc eq "NA" || abs($log2fc)<$log2FC);

		if($log2fc >$log2FC && $pval<$Pval ){
			$summary{"$ctrl\t$case"}{"up"}++;
			#print ALL "$geneID\n";
			print UP "$_\n";
			print UP_LIST "$geneID\n";
		}elsif($log2fc < -$log2FC && $pval<$Pval){
			$summary{"$ctrl\t$case"}{"down"}++;
			#print ALL "$geneID\n";
			print DOWN "$_\n";
			print DOWN_LIST "$geneID\n";
		}
	}

	close FILE;
	#close ALL;
	close UP;
	close DOWN;
	close UP_LIST;
	close DOWN_LIST;
}

open OUT,">$outdir/DESeq_Results/DEG_stat.txt";
print OUT "Control\tTreat\tUp-regulated\tDown-regulated\tTotal\n";
foreach my $com (keys %summary) {
	print OUT join("\t",$com,$summary{$com}{"up"}, $summary{$com}{"down"}, ($summary{$com}{"down"}+$summary{$com}{"up"})),"\n";
}
close OUT;

`Rscript $Bin/DEG_stat.r $outdir/DESeq_Results/DEG_stat.txt $outdir/DESeq_Results`;

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 read_count.sampleA_vs_sampleB.DESeq.DE_results read_count.sampleB_vs_sampleC.DESeq.DE_results ... -o DEG_stat.txt [-log2FC 1 -Pval 0.05]
Options:
	-o <file>	output file, forced
	-log2FC <float>	threthold of log2foldchange,postive number,default 1
	-Pval <float>	threthold of pvalue, default 0.05
	-h|help         help
USAGE
        print $usage;
        exit;
}
