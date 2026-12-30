#Assembly statistics 
#数据评价的参数包括两个部分，即Contigs的数据评价和Scaffolds的数据评价
#每一种类型的数据评价均包括如下评价参数：
#Min sequence length
#Max Sequence length
#Sequence number
#N20
#N50
#N80
#Total sequence length
#Assembly size
#GC content
#Sequence number greater than 1 kbps
#TOP 10 sequences

#!perl -w
use strict;
use Bio::SeqIO;

if(@ARGV != 2)  {
	print "perl Assembly_stat.pl Input prefix \n";
	exit;
}

#obtain the input file and output file name
my ($input, $output) = @ARGV;

open(OUT, ">>$output") || die "could not open.\n";

my $in = Bio::SeqIO->new(-file => $input, -format => "fasta");

my $min = 0;
my $max = 0;
my %N20;
my %N50;
my %N90;
my $seq_number = 0;
my $total_sequence_length = 0;
my $assembly_size = 0;
my $GC_content = 0;
my $GC_number = 0;
my $N_number = 0;
my $M_number = 0;#A or C
my $R_number = 0;#A or G
my $W_number = 0;#A or T
my $S_number = 0;#C or G
my $Y_number = 0;#C or T
my $K_number = 0;#G or T
my $V_number = 0;#A or G or C
my $H_number = 0;#A or C or T
my $D_number = 0;#A or G or T
my $B_number = 0;#C or G or T
my $N_rate = 0;
my $Seqs_greater_than_1kb = 0;

my @x;
    
while(my $seq = $in->next_seq)  {
    if($seq->length >= 0)  {
        $seq_number++;
        push @x, $seq->length;
        $GC_number += $seq->seq =~ tr/cgCG/cgCG/;
        $total_sequence_length += $seq->seq =~ tr/atcgATCG/atcgATCG/;
        $N_number += $seq->seq =~ tr/nN/nN/;
        $M_number += $seq->seq =~ tr/mM/mM/;
        $R_number += $seq->seq =~ tr/rR/rR/;
        $W_number += $seq->seq =~ tr/wW/wW/;
        $S_number += $seq->seq =~ tr/sS/sS/;
        $Y_number += $seq->seq =~ tr/yY/yY/;
        $K_number += $seq->seq =~ tr/kK/kK/;
        $V_number += $seq->seq =~ tr/vV/vV/;
        $H_number += $seq->seq =~ tr/hH/hH/;
        $D_number += $seq->seq =~ tr/dD/dD/;
        $B_number += $seq->seq =~ tr/bB/bB/;
        if($seq->length >= 1000)  {
              $Seqs_greater_than_1kb++;
        }     
    }
} 
@x = sort {$a <=> $b} @x;
$min = $x[0];
$max = $x[-1];
$seq_number = @x;
%N20 = nn0(20, $total_sequence_length, @x);
%N50 = nn0(50, $total_sequence_length, @x);
%N90 = nn0(90, $total_sequence_length, @x);
$GC_content = $GC_number/$total_sequence_length;
$N_rate = $N_number/$total_sequence_length;

#将结果输出文件中
print OUT "File:\t", $input, "\n";
print OUT "Min sequence length:\t", $min, "\n";
print OUT "Max sequence length:\t", $max, "\n";
print OUT "Total sequence number:\t", $seq_number, "\n";
print OUT "N20:\t", $N20{'length'}, "\n";
print OUT "N20 Number:\t", $N20{'num'}, "\n";
print OUT "N50:\t", $N50{'length'}, "\n";
print OUT "N50 Number:\t", $N50{'num'}, "\n";
print OUT "N90:\t", $N90{'length'}, "\n";
print OUT "N90 Number:\t", $N90{'num'}, "\n";
print OUT "N number:\t", $N_number, "\n";
print OUT "N rate:\t", $N_rate, "\n";
print OUT "Total sequence length:\t", $total_sequence_length, "\n";
print OUT "GC content %:\t", $GC_content*100, "\n";
print OUT "Sequences greater than 1kb:\t", $Seqs_greater_than_1kb, "\n";
print OUT "minor base:\n";
print OUT "\tM number:\t$M_number\t(it's A or C)\n";
print OUT "\tR number:\t$R_number\t(it's A or G)\n";
print OUT "\tW number:\t$W_number\t(it's A or T)\n";
print OUT "\tS number:\t$S_number\t(it's C or G)\n";
print OUT "\tY number:\t$Y_number\t(it's C or T)\n";
print OUT "\tK number:\t$K_number\t(it's G or T)\n";
print OUT "\tV number:\t$V_number\t(it's A or G or C)\n";
print OUT "\tH number:\t$H_number\t(it's A or C or T)\n";
print OUT "\tD number:\t$D_number\t(it's A or G or T)\n";
print OUT "\tB number:\t$B_number\t(it's C or G or T)\n\n";


sub nn0  {
    my $nnn = shift @_;
    my $total = shift @_;
    my @nnall = @_;
    my $nnsum = 0;
    my %nnn_results =0;
    my $nnn_num = 0;
    my $nnn_length = 0;
    while(@nnall > 0 && ($nnsum < $nnn/100*$total))  {
        my $x = pop @nnall;
        $nnsum += $x;
        $nnn_num++;
        $nnn_length = $x;
    }
    $nnn_results{'num'} = $nnn_num;
    $nnn_results{'length'} = $nnn_length;
    return %nnn_results;    
}
