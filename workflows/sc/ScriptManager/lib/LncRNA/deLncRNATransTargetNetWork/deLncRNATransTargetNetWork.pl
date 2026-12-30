#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename);
my $BEGIN_TIME=time();

my ($deg, $deLnc, $trans, $outdir, $mRNALog2FC, $mRNAPval, $lncRNALog2FC, $lncRNAPval, $mRNAMode);
GetOptions(
    "help|?" =>\&USAGE,
    "deg:s" =>\$deg,
    "deLnc:s" =>\$deLnc,
    "trans:s" =>\$trans,
	"mRNALog2fc:s"=>\$mRNALog2FC,
	"mRNAPval:s"=>\$mRNAPval,
	"lncRNALog2fc:s"=>\$lncRNALog2FC,
	"lncRNAPval:s"=>\$lncRNAPval,
	"mRNAMode:s" =>\$mRNAMode,
    "o:s"=>\$outdir,
);
&USAGE unless ($deg && $deLnc && $trans);
$mRNALog2FC||=1;
$mRNAPval||=0.05;
$lncRNALog2FC||=1;
$lncRNAPval||=0.05;
$outdir ||=".";
$mRNAMode ||= "de";
mkdir $outdir unless (-d $outdir);

my ($mRNAContrast)= basename($deg) =~/\w+\.(\S+_vs_\S+)\.\w+\.DE_results/;
my ($lncRNAContrast)= basename($deLnc) =~/\w+\.(\S+_vs_\S+)\.\w+\.DE_results/;
die "mRNAContrast $mRNAContrast is not equal to lncRNAContrast $lncRNAContrast!" if $mRNAContrast ne $lncRNAContrast;

my %deMRNA;
my %deLncRNA;
open VERTEX, ">$outdir/$lncRNAContrast.attributes.txt";
print VERTEX join("\t", "gene_id", "Regulation", "Type"),"\n";

open DEG, $deg or die $!;
while (<DEG>) {
	chomp;
	next if(/^id/);
	my ($geneID, $log2fc, $pval) = (split /\t/)[0, 5, 6];

	#next if ($pval eq "NA" || $pval>$mRNAPval || $log2fc eq "NA" || abs($log2fc)<$mRNALog2FC);

	if($log2fc >$mRNALog2FC && $pval<$mRNAPval ){
		$deMRNA{$geneID} = "up";
		print VERTEX "$geneID\tup\tmRNA\n";
	}elsif($log2fc < -$mRNALog2FC && $pval<$mRNAPval){
		$deMRNA{$geneID} = "down";
		print VERTEX "$geneID\tdown\tmRNA\n";
	}elsif($mRNAMode eq "all"){ # if $mRNAMode is 'de',   non-differential-expression mRNA genes don't need to be recorded in %deMRNA
		$deMRNA{$geneID} = "Nodiff";
		print VERTEX "$geneID\tNodiff\tmRNA\n";
	}
}
close DEG;

open DELNC, $deLnc or die $!;
while (<DELNC>) {
	chomp;
	next if(/^id/);
	my ($transID, $log2fc, $pval) = (split /\t/)[0, 5, 6];

	next if ($pval eq "NA" || $pval>$lncRNAPval || $log2fc eq "NA" || abs($log2fc)<$lncRNALog2FC);

	if($log2fc >$lncRNALog2FC && $pval<$lncRNAPval ){
		$deLncRNA{$transID} = "up";
		print VERTEX "$transID\tup\tlncRNA\n";
	}elsif($log2fc < -$lncRNALog2FC && $pval<$lncRNAPval){
		$deLncRNA{$transID} = "down";
		print VERTEX "$transID\tdown\tlncRNA\n";
	}
}
close DELNC;
close VERTEX;

open PAIR, ">$outdir/$lncRNAContrast.network.txt";
print PAIR "Node1\tNode2\n";
open TRANS, $trans or die $!;
while (<TRANS>) {
	chomp;
	next if /lncRNATransID\t/;
	my @c=split /\t/;
	next unless $deMRNA{$c[1]} && $deLncRNA{$c[0]};

	print PAIR "$c[0]\t$c[1]\n";
}
close TRANS;
close PAIR;

#`cut -f 1,2 $trans > $outdir/pair && sed -i '1c node1\tnode2' $outdir/pair`;

`Rscript $SCRIPT_PATH->{'Interaction-network'} -P $outdir/$lncRNAContrast.network.txt -V $outdir/$lncRNAContrast.attributes.txt -T DESeq -O $outdir/$lncRNAContrast`;

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -deg read_count.sampleA_vs_sampleB.DESeq.DE_results -deLnc transcript_count.sampleB_vs_sampleC.lncRNA.DE_results -trans trans_target.xls [-o outdir -mRNALog2fc 1 -mRNAPval 0.05 -lncRNALog2fc 1 -lncRNAPval 0.05 -mRNAMode de]
Options:
	-deg <file>	DESeq result of mRNA gene, forced
	-deLnc <file>	DESeq result of lncRNA transcript, forced
	-trans <file>	trans_target.xls, forced
	-o <dir>	output directory, forced
	-mRNALog2fc <float>	threthold of log2foldchange of mRNA, postive number, default 1
	-mRNAPval <float>	threthold of pvalue of mRNA, default 0.05
	-lncRNALog2fc <float>	threthold of log2foldchange of lncRNA, postive number, default 1
	-lncRNAPval <float>	threthold of pvalue of lncRNA, default 0.05
	-mRNAMode <str>	"de" or "all", only differential expression/all mRNA genes of an interaction pair can be in network, default de
	-h|help         help
USAGE
        print $usage;
        exit;
}
