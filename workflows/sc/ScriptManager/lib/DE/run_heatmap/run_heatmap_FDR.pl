use strict;
use warnings;
use ScriptManager;
use Carp qw(cluck);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($group, $fpkm, $outdir, $log2fc, $pval);
GetOptions(
        "help|?" =>\&USAGE,
        "g:s"=>\$group,
        "fpkm:s"=>\$fpkm,
        "log2fc:s"=>\$log2fc,
        "pval:s"=>\$pval,
        "o:s"=>\$outdir,
);
&USAGE unless ( @ARGV && $fpkm && $group);
$log2fc||=1;
$pval||=0.05;
$outdir ||=".";
mkdir $outdir unless -d $outdir;

my %group;
open GROUP, $group or die $!;
while(<GROUP>){
	chomp;
	my @c = split /\t/;
	 push @{$group{$c[0]}}, $c[1];
}
close GROUP;

foreach my $argv (@ARGV){
	my ($group1, $group2) = basename($argv) =~/\w+\.(\S+)_vs_(\S+)\.\w+\.DE_results/;

	#create group.txt
	open OUT, ">$outdir/$group1\_vs_$group2\.group.txt";
	print OUT join("\n",  map { "$group1\t$_" } @{$group{$group1}} ), "\n";
	print OUT join("\n",  map { "$group2\t$_" } @{$group{$group2}} ), "\n";
	close OUT;

	#plot heatmap
	my $cmd = "awk '{if((\$6 > $log2fc || \$6 < -$log2fc) && \$8 < $pval ){print \$1}}' $argv".
		" | sort | uniq > $outdir/$group1\_vs_$group2\.DEG_list".
		" && Rscript $SCRIPT_PATH->{'DE-heatmap'} -l $outdir/$group1\_vs_$group2\.DEG_list -exp $fpkm -sample $outdir/$group1\_vs_$group2\.group.txt -prefix $outdir/$group1\_vs_$group2";
	`$cmd`;
}

my $cmd = "cat ".join(" ", @ARGV)." | awk '{if((\$6 > $log2fc || \$6 < -$log2fc) && \$8 < $pval ){print \$1}}'".
	" | sort | uniq > $outdir/all.DEG_list".
	" && Rscript $SCRIPT_PATH->{'DE-heatmap'} -l $outdir/all.DEG_list -exp $fpkm -sample $group -prefix $outdir/all";
`$cmd`;

sub USAGE {
        my $usage=<<"USAGE";
Usage:perl $0 -g group.txt  -fpkm fpkm read_count.A_vs_B.DESeq.DE_results read_count.B_vs_C.DESeq.DE_results -o out_dir -log2fc 1 -pval 0.05
Options:
        -g <file>		group.txt, forced
        -fpkm <file>     fpkm, forced
        -log2fc <float>	threthold of log2foldchange, postive number, default 1
        -pval <float>	threthold of pvalue, default 0.05
        -o <dir>        output dir,forced
        -h      help

USAGE
        print $usage;
        exit;
}
