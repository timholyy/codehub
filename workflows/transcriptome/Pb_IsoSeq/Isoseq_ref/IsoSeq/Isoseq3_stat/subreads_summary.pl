#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
my $BEGIN_TIME=time();

my ($dOut,$fIn,$sample);
GetOptions(
        "help|?" =>\&USAGE,
		"i:s"=>\$fIn,
        "o:s"=>\$dOut,
        "s:s"=>\$sample,
);
&USAGE unless (-f $fIn and $sample);
$dOut||="./";

open SAM,"samtools view $fIn |" or die $!;
my ($total_bases,$total_sequence,%len,$gc,$gt1k);
while(<SAM>){
	chomp;
	my ($name,$seq)=(split /\t/)[0,9];
	my $len=length($seq);
	$len{$len}++;
	$gc+=()=$_=~/([gcGC])/g;
	$total_sequence++;
	$total_bases+=$len;
	$gt1k++ if($len > 1000);
}
close SAM;

my $min_length;my $max_length;
my $n50;

open OUT,">$dOut/$sample.Length.stat";
print OUT "Read Length\tNumber\n";
my $len_scale=0;
my $len_num=0;
my $step_sum;
foreach my $len(sort {$a <=>$b } keys %len){
		$min_length||=$len;
		$max_length=$len;
        if($len>=$len_scale+200){
                print OUT "$len_scale\t$len_num\n";
                $len_scale+=200;
                $len_num=0;
        }
        $len_num+=$len{$len};
		$step_sum+=$len{$len} * $len;
		$n50=$len if ($step_sum > 0.5 * $total_bases && !defined $n50) ;
		
}
print OUT "$len_scale\t$len_num\n";
close OUT;

open OUT,">$dOut/$sample.subreads.summary";
print OUT join("\t","Sample","Total sequence number","Total bases","GC %","Max length","Min length","N50","Sequence greater than 1kbp"),"\n";
print OUT join("\t",$sample,$total_sequence,$total_bases,sprintf("%.2f",$gc*100/$total_bases),$max_length,$min_length,$n50,$gt1k),"\n";
close OUT;

`Rscript $Bin/roi_stat.r $dOut/$sample.Length.stat $dOut/$sample.Length.png`;
`Rscript $Bin/roi_stat.r $dOut/$sample.Length.stat $dOut/$sample.Length.pdf`;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0  -i subreads.bam -o outdir -s sampleid
Description:stat subreads 
Options:
        -i <bam>	  subreads.bam
        -s <string>	  sample id for bam file
        -o <dir>        output dir, optional, default ./
        -h|help help

USAGE
        print$usage;
        exit;
}
