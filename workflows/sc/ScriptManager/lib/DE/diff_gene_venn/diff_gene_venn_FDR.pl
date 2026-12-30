#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin);
my $BEGIN_TIME=time();

my ($in,$out_dir,$log2FC,$Pval);
GetOptions(
        "help|?" =>\&USAGE,
        "log2FC:s"=>\$log2FC,
        "Pval:s"=>\$Pval,
        "o:s"=>\$out_dir,
);
&USAGE unless (@ARGV);
die "ERROR:Group number is less than 2! Cannot plot venn and venn matrix!\n" if(scalar(@ARGV) <= 1);
$log2FC=1 if(!defined $log2FC);
$Pval||=0.05;
$out_dir ||=".";
mkdir $out_dir unless (-d $out_dir);

open VENN,">$out_dir/files";
my %sum;
my @contrast;
foreach my $DE_result (@ARGV){
   	my ($contrast)=$DE_result=~/\w+\.([\w-]+_vs_[\w-]+)\.\w+.DE_results/;
	push @contrast,$contrast;
    print VENN $contrast."\t".$DE_result,"\n";

	open DE,$DE_result or die $!;
	while(<DE>){
		next if(/^id/);
		chomp;
		my ($gene,$log2fc,$pval)=(split /\t/)[0,5,7];
		#next if($pval eq "NA" || $pval>$Pval || $log2fc eq "NA" || abs($log2fc)<$log2FC);
		next if($pval eq "NA" || $log2fc eq "NA");
		if($log2fc >$log2FC && $pval<$Pval ){
			$sum{$gene}{$contrast}{"de"}="up";
		}elsif($log2fc < -$log2FC && $pval<$Pval){
			$sum{$gene}{$contrast}{"de"}="down";
		}
		$sum{$gene}{$contrast}{"log2fc"}=$log2fc;
		$sum{$gene}{$contrast}{"pval"}=$pval;
	}
	close DE;
}
close VENN;

#plot upset
my $cmd = "perl /Business/psn_company/t01/public/ScriptManager/lib/DE/make_deseq_matrix_to_upset/make_deseq_matrix_to_upset_FDR.pl -i $out_dir/files -o $out_dir/matrix -p $Pval -f $log2FC && Rscript $SCRIPT_PATH->{'DE-plot_upset'} -i $out_dir/matrix -o $out_dir";
`$cmd`;

# generate diff_gene_of_all_groups.txt
open SUM,">$out_dir/diff_gene_of_all_groups.txt";
print SUM join("\t","gene_id",map { "$_\_de\t$_\_log2fc\t$_\_pval" } @contrast),"\n";
foreach my $gene (keys %sum){
	print SUM join("\t",$gene,map {($sum{$gene}{$_}{"de"}||"-")."\t".($sum{$gene}{$_}{"log2fc"}||"-")."\t".($sum{$gene}{$_}{"pval"}||"-")} @contrast),"\n";
}
close SUM;

#if group number < 6, then plot
if(scalar(@ARGV) <6){
	`Rscript /Business/psn_company/t01/public/ScriptManager/lib/DE/venn_DEGs/venn_DEGs_FDR.r -i $out_dir/files -o $out_dir -l $log2FC -p $Pval`;
}else{
        print "WARNING:Group number is more than 5 or less than 2! Cannot plot venn!\n";
}

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 read_count.sampleA_vs_sampleB.DESeq.DE_results read_count.sampleB_vs_sampleC.DESeq.DE_results ... [-o out_dir -log2FC 1 -Pval 0.05]
Options:
        -o <file>       output file, forced
        -log2FC <float> threthold of log2foldchange,postive number,default 1
        -Pval <float>   threthold of pvalue, default 0.05
        -h|help         help
USAGE
        print $usage;
        exit;
}
