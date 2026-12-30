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
&USAGE unless ($ARGV[0]);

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

open OUT,">$out_dir/$sample.subreads.summary";
print OUT join("\t","Sample","Total sequence number","Total bases","GC %","Max length","Min length","N50","Sequence greater than 1kbp"),"\n";
print OUT join("\t",$sample,$roi,$base_of_roi,int($base_of_roi/$roi),sprintf("%.2f",$rq_sum/$roi),sprintf("%.2f",$np_sum/$roi)),"\n";
close OUT;

`Rscript $Bin/roi_stat.r $out_dir/$sample.Quality.stat $out_dir/$sample.Quality.png`;
`Rscript $Bin/roi_stat.r $out_dir/$sample.Quality.stat $out_dir/$sample.Quality.pdf`;
`Rscript $Bin/roi_stat.r $out_dir/$sample.Length.stat $out_dir/$sample.Length.png`;
`Rscript $Bin/roi_stat.r $out_dir/$sample.Length.stat $out_dir/$sample.Length.pdf`;
`Rscript $Bin/roi_stat.r $out_dir/$sample.Num_of_Passes.stat $out_dir/$sample.Num_of_Passes.png`;
`Rscript $Bin/roi_stat.r $out_dir/$sample.Num_of_Passes.stat $out_dir/$sample.Num_of_Passes.pdf`;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0  sampleA:sampleA.bam [-o outdir -min_rq 0.9]
Description:stat roi 
Options:
        -min_rq <float>	minimal read quality to be stat, keep same as --minPredictedAccuracy parameter of smrtlink ccs program, default 0.9
        -o <dir>        output dir, optional, default ./
        -h|help help

USAGE
        print$usage;
        exit;
}
