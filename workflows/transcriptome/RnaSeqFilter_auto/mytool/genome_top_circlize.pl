#!/usr/bin/perl
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use threads;
use Cwd qw(abs_path getcwd);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use PerlPackage::gtf_parser::gtf_parser;

my $BEGIN_TIME=time();

my($outdir, $top, $gtf, $cytoBand, $chr_list, $type, $log2FC, $Pval);
GetOptions(
	"h|?" =>\&USAGE,
	"o:s" =>\$outdir,
	"top:s"=>\$top,
	"c:s" =>\$cytoBand,
	"chr_list:s" =>\$chr_list,
	"g:s" =>\$gtf,
	"t:s" =>\$type,
	"log2fc:s" =>\$log2FC,
	"pval:s" =>\$Pval,
);
&USAGE unless ($gtf && $cytoBand && @ARGV);
$log2FC ||=1;
$Pval ||=0.05;
$outdir ||= ".";
$type ||= "gene";
mkdir $outdir unless (-d $outdir);
my $num;
my %chr;
if($chr_list){
	open CHR, $chr_list or die $!;
	my @chr = <CHR>;
	chomp @chr;
	close CHR;
	if ($top) {
		@chr=@chr[0..$top-1];
	}
	map {$chr{$_}=1 } @chr;
}

my %gtf;
my $parser=PerlPackage::gtf_parser::gtf_parser->new(file=>$gtf);
if($type eq "gene"){
	while( my $gene=$parser->next_gene() ){
		next if (keys %chr) && !$chr{$gene->{"seqname"}};
		$gtf{$gene->{"gene_id"}}{"seqname"} = $gene->{"seqname"};
		$gtf{$gene->{"gene_id"}}{"start"} = $gene->{"start"};
		$gtf{$gene->{"gene_id"}}{"end"} = $gene->{"end"};
		$gtf{$gene->{"gene_id"}}{"strand"} = $gene->{"strand"};
	}
}elsif($type eq "transcript"){
	while( my $transcript = $parser->next_transcript() ){
		next if (keys %chr) && !$chr{$transcript->{"seqname"}};
		$gtf{$transcript->{"transcript_id"}}{"seqname"} = $transcript->{"seqname"};
		$gtf{$transcript->{"transcript_id"}}{"start"} = $transcript->{"start"};
		$gtf{$transcript->{"transcript_id"}}{"end"} = $transcript->{"end"};
		$gtf{$transcript->{"transcript_id"}}{"strand"} = $transcript->{"strand"};
	}
}else{
	die "[ERROR] -type $type is neither gene nor transcript!\n";
}

my @positions;
foreach my $argv (@ARGV){
	my ($group1, $group2) = $argv =~ /\w+\.([\w-]+)_vs_([\w-]+)\.\w+.DE_results/;

	open IN, $argv or die $!;
	open OUT, ">$outdir/$group1\_vs_$group2.position";
	print OUT join("\t", "Chromosome", "Start", "End", "Strand", "GeneName", "log2FC", "pvalue", "color"), "\n";
	while(<IN>){
		chomp;
		next if /baseMean/;
		my ($geneID, $log2fc, $pval) = (split /\t/)[0,5,6];

		next if (keys %chr) && !$gtf{$geneID};
		next if($pval eq "NA" || $log2fc eq "NA");
		my $color;
	        if($log2fc >$log2FC && $pval<$Pval ){
			$color = "red";
		}elsif($log2fc < -$log2FC && $pval<$Pval){
			$color = "green";
		}else{
			$color = "grey";
		}
		print OUT join("\t", $gtf{$geneID}{"seqname"}, $gtf{$geneID}{"start"}, $gtf{$geneID}{"end"}, $gtf{$geneID}{"strand"}, $geneID, $log2fc, $pval, $color), "\n";
	}
	close IN;

	push @positions, "$outdir/$group1\_vs_$group2.position";
}

if ($top) {
	open (IN,"$cytoBand") or die $!;
	open (OUT,">$outdir/cytoband_$top.txt") or die $!;

	while (<IN>) {
		chomp;
		next unless ($chr{(split/\t/,$_)[0]});
		print OUT "$_\n";
	}
	$cytoBand="$outdir/cytoband_$top.txt";
}

my $cmd = "Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/DE/genome_circlize/PROGRAM_genome_circlize.R -cytoBand $cytoBand -position ".join(",", @positions)." -out $outdir/genomeCircos.pdf";
print "$cmd\n";
`$cmd`;

sub USAGE {
	my $usage=<<"USAGE";
Usage:perl $0 -c cytoBand.txt -g reference.gtf [ -t gene -log2fc 1 -pval 0.05 -o outdir -chr_list ]
Options:
	-top <top>	top chr, optional
	-c <file>	cytoBand.txt, forced
	-g <file>	reference.gtf, forced
	-chr_list <file>	chromosome list to plot, one chromosome per line, optional
	-t <str>	gene or transcript, optional, default gene
	-o <dir>	outdir, optional, default ./
	-log2fc <float> threthold of log2foldchange,postive number,default 1
	-pval <float>   threthold of pvalue, default 0.05
	-h	help

USAGE
	print $usage;
	exit;
}
