#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename);
my $BEGIN_TIME=time();

my ($pair, $outdir, $log2FC, $Pval, $ppiScore, $mode, $useGeneID);
GetOptions(
	"help|?" =>\&USAGE,
	"pair:s" =>\$pair,
	"log2fc:s"=>\$log2FC,
	"pval:s"=>\$Pval,
	"score:s"=>\$ppiScore,
	"mode:s" =>\$mode,
	"useGeneID!"=>\$useGeneID,
	"o:s"=>\$outdir,
);
&USAGE unless ($pair && @ARGV);
$log2FC =1 if !defined $log2FC;
$Pval ||=0.05;
$ppiScore ||=0.95;
$mode ||= "both";
$outdir ||=".";
mkdir $outdir unless (-d $outdir);

# read ppi pair from infile, and filter pairs with score < $ppiScore
my %pair;
open IN, $pair or die $!;
while (<IN>) {
	chomp;
	next if /^Node1/;
	my @c=split /\t/;
	next if $c[2] < $ppiScore;
	$pair{"$c[0]\t$c[1]"} = $c[2];
}
close IN;

foreach my $argv (@ARGV){
	my ($contrast)= basename($argv) =~/(\S+_vs_\S+)\.DESeq.xls/;

	my %de;
	my %geneName;
	open VERTEX, ">$outdir/$contrast.attributes.txt";
	print VERTEX join("\t", "gene_id", "Regulation", "Type","Degree"),"\n";
	open DEG, $argv or die $!;

        # leave non-duplicated gene name in attributes.txt
        my %dup;
        my $head=<DEG>;
        chomp $head;
        my @heads=split "\t",$head;
	my ($geneNameCol) = $useGeneID ? (0) : grep { $heads[$_] eq "Name" } (0..$#heads);
	while (<DEG>) {
		chomp;
		#next if(/^id/);
		my ($geneID, $geneName, $log2fc, $pval) = (split /\t/)[0, $geneNameCol, 5, 6];
		$geneName{$geneID} = !$useGeneID && $geneName && $geneName ne "-" ? $geneName : $geneID;
		
		next if $dup{$geneName{$geneID}};
		$dup{$geneName{$geneID}} = 1;
		if($log2fc >$log2FC && $pval<$Pval ){
			$de{$geneID} = "up";
		#	print VERTEX $geneName{$geneID}."\tup\tmRNA\n";
		}elsif($log2fc < -$log2FC && $pval<$Pval){
			$de{$geneID} = "down";
		#	print VERTEX $geneName{$geneID}."\tdown\tmRNA\n";
		}elsif($mode ne "both"){ # if $mode is "both",  genes not differential expressed don't need to be recorded in %de 
			$de{$geneID} = "Nodiff";
		#	print VERTEX $geneName{$geneID}."\tNodiff\tmRNA\n";
		}
	}
	close DEG;
	#close VERTEX;

	open PAIR, ">$outdir/$contrast.network.txt";
        my %info;
	print PAIR "Node1\tNode2\tScore\n";
	foreach my $pair (keys %pair){
		my ($node1, $node2) = split /\t/, $pair;
		next unless $de{$node1} && $de{$node2};

		# if $mode is "both", both nodes of a interaction pair should be differetial expression genes
		# else either node of a interaction pair should be differetial expression genes
		if($mode eq "both"){
			$info{$geneName{$node1}}{$geneName{$node2}}=1;
			$info{$geneName{$node2}}{$geneName{$node1}}=1;
			print PAIR "$geneName{$node1}\t$geneName{$node2}\t$pair{$pair}\n";
		}else{
			if ($de{$node1} ne "Nodiff" || $de{$node2} ne "Nodiff"){ 
				$info{$geneName{$node1}}{$geneName{$node2}}=1;
				$info{$geneName{$node2}}{$geneName{$node1}}=1;
				print PAIR "$geneName{$node1}\t$geneName{$node2}\t$pair{$pair}\n" 
			}else{ 
				undef;}
		}
	}
	close PAIR;
	open DEG, $argv or die $!;
        $head=<DEG>;
	my %dup2;
	while (<DEG>) {
		chomp;
		#next if(/^id/);
		my ($geneID, $geneName, $log2fc, $pval) = (split /\t/)[0, $geneNameCol, 5, 6];
		#$geneName{$geneID} = !$useGeneID && $geneName && $geneName ne "-" ? $geneName : $geneID;
		
		next if $dup2{$geneName{$geneID}};
		$dup2{$geneName{$geneID}} = 1;
		
		#my $degree=(keys %{$info{$d[0]}});
		my $degree=(exists $info{$geneName{$geneID}} ? keys %{$info{$geneName{$geneID}}} : 0);
		if($log2fc >$log2FC && $pval<$Pval ){
			#$de{$geneID} = "up";
			print VERTEX $geneName{$geneID}."\tup\tmRNA\t$degree\n";
		}elsif($log2fc < -$log2FC && $pval<$Pval){
			#$de{$geneID} = "down";
			print VERTEX $geneName{$geneID}."\tdown\tmRNA\t$degree\n";
		}elsif($mode ne "both"){ # if $mode is "both",  genes not differential expressed don't need to be recorded in %de 
			#$de{$geneID} = "Nodiff";
			print VERTEX $geneName{$geneID}."\tNodiff\tmRNA\t$degree\n";
		}
	}
	close DEG;
        close VERTEX;
	print "Rscript $SCRIPT_PATH->{'Interaction-network'} -P $outdir/$contrast.network.txt -V $outdir/$contrast.attributes.txt -T DESeq -O $outdir/$contrast\n";
	eval {system("Rscript $SCRIPT_PATH->{'Interaction-network'} -P $outdir/$contrast.network.txt -V $outdir/$contrast.attributes.txt -T DESeq -O $outdir/$contrast")};
	if (!-f "$outdir/$contrast.network.pdf") {
		my $script=$SCRIPT_PATH->{'Interaction-network'};
		$script=~s/[^\/]+$/plotCorrect_network.r/;
		`Rscript $script -P $outdir/$contrast.network.txt -V $outdir/$contrast.attributes.txt -T DESeq -O $outdir/$contrast `
	}

}


sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -pair protein.links.txt [-o outdir -log2fc 1 -pval 0.05 -score 0.95 -mode both -useGeneID ] read_count.sampleA_vs_sampleB.DESeq.DE_results read_count.sampleB_vs_sampleC.DESeq.DE_results ...
Options:
	-pair <file>	interaction protein pair file, forced
	-log2fc <float>	threthold of log2foldchange of DESeq result, postive number, default 1
	-pval <float>	threthold of pvalue of DESeq result, default 0.05
	-score <float>	threthold to filter ppi pairs, default 0.95
	-mode <str>	"both" or "either", both nodes/either node of an interaction pair in network should be differetial expression genes, default both
	-useGeneID	forcedly use geneID instead of geneName on plot
	-o <dir>	output directory, forced
	-h|help         help
USAGE
        print $usage;
        exit;
}
