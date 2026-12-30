#!perl -w
use strict;
if(@ARGV != 3)  {
    print "perl SOAPec.pl fq1 fq2 Output \n";
    exit;
}
my ($fq1, $fq2, $output) = @ARGV;
open(OUT, "> list") || die $!;
print OUT $fq1, "\n";
print OUT $fq2, "\n";
close OUT;
my $prefix;
my @temp1 = split /_/, $fq1;
$prefix = $temp1[0];
system("/PERSONALBIO/work/genome/g00/software/biosoftware/SOAPec/SOAPec_src_v2.03/bin/KmerFreq_AR -k 17 -t 32 -q 33 -p $prefix list");
my $cz = $prefix . ".freq.cz";
my $len = $prefix . ".freq.cz.len";
my $stat = $prefix . ".freq.stat";
my $estimate = $prefix . ".genome_estimate";
my $QC = "list.QC.xls";
my @temp;
push @temp, $cz, $len, $stat, $estimate, $QC;
system("/PERSONALBIO/work/genome/g00/software/biosoftware/SOAPec/SOAPec_src_v2.03/bin/Corrector_AR -k 17 -l 2 -L 2 -Q 33 -t 32 -o 3 $cz $len list");
my $outfq1 = $fq1 . ".cor.pair_1.fq";
my $outfq2 = $fq2 . ".cor.pair_2.fq";
my $R1 = $output . "_cor_R1.fq";
my $R2 = $output . "_cor_R2.fq";
system("mv $outfq1 $R1");
system("mv $outfq2 $R2");
my $sg_fq = $fq1 . ".cor.single.fq";
my $stat1 = $fq1 . ".cor.stat";
my $stat2 = $fq2 . ".cor.stat";
my $sg_fq_stat = $fq1 . ".cor.pair.single.stat";
push @temp, $sg_fq, $stat1, $stat2, $sg_fq_stat;
system("rm @temp");
