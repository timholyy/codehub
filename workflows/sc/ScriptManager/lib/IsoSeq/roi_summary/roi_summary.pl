#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
my $BEGIN_TIME=time();

my ($out_dir,$min_rq);
GetOptions(
        "help|?" =>\&USAGE,
	"min_rq:s"=>\$min_rq,
        "o:s"=>\$out_dir,
);
&USAGE unless ($ARGV[0]);
$out_dir ||=".";
$min_rq ||=0.9;
mkdir $out_dir unless (-d $out_dir);

my ($sample,$bam)=split /:/,$ARGV[0];

open SAM,"$PATH_IN_ENV->{'samtools'} view $bam |" or die $!;
my %np;
my %rq;
my %len;
my ($roi,$base_of_roi,$rq_sum,$np_sum);
while(<SAM>){
	chomp;
	my ($np)= $_=~/np:i:(\d+)/;
	my ($rq)= $_=~/rq:f:(\d+\.?\d*)/;
	my ($name,$seq)=(split /\t/)[0,9];
	my $len=length($seq);
	$np{$np}++;
	$rq{$rq}++;
	$len{$len}++;
	$roi++;
	$base_of_roi+=$len;
	$rq_sum+=$rq;
	$np_sum+=$np;
}
close SAM;

open OUT,">$out_dir/$sample.Num_of_Passes.stat";
print OUT "Number of Passes\tNumber\n";
map { print OUT "$_\t$np{$_}\n" } sort {$a <=>$b } keys %np;
close OUT;

open OUT,">$out_dir/$sample.Quality.stat";
print OUT "Quality\tNumber\n";
my $rq_scale=$min_rq;
my $rq_num=0;
foreach my $rq(sort {$a <=>$b } keys %rq){
	if($rq>=$rq_scale+(1-$min_rq)/80){
		print OUT sprintf("%.5f",$rq_scale)."\t$rq_num\n";
		$rq_scale+=(1-$min_rq)/80;
		$rq_num=0;
	}
	$rq_num+=$rq{$rq};
}
print OUT sprintf("%.5f",$rq_scale)."\t$rq_num\n";
close OUT;

open OUT,">$out_dir/$sample.Length.stat";
print OUT "Read Length\tNumber\n";
my $len_scale=0;
my $len_num=0;
foreach my $len(sort {$a <=>$b } keys %len){
        if($len>=$len_scale+200){
                print OUT "$len_scale\t$len_num\n";
                $len_scale+=200;
                $len_num=0;
        }
        $len_num+=$len{$len};
}
print OUT "$len_scale\t$len_num\n";
close OUT;

open OUT,">$out_dir/$sample.ROI.summary";
print OUT join("\t","Sample","Reads of Insert","Read bases of insert","Mean Read Length of Insert","Mean Read Quality of Insert","Mean Number of Passes"),"\n";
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
