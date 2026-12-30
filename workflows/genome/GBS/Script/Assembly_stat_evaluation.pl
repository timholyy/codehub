#Assembly statistics 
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
my $N_rate = 0;
my $Seqs_greater_than_1kb = 0;

my @x;
    
while(my $seq = $in->next_seq)  {
    if($seq->length >= 200)  {
        $seq_number++;
        push @x, $seq->length;
        $GC_number += $seq->seq =~ tr/cgCG/cgCG/;
        $total_sequence_length += $seq->seq =~ tr/atcgATCG/atcgATCG/;
        $N_number += $seq->seq =~ tr/nN/nN/;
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
print OUT "GC content:\t", $GC_content, "\n";
print OUT "Sequences greater than 1kb:\t", $Seqs_greater_than_1kb, "\n\n";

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
