#!perl -w
use strict;
use Bio::SeqIO;
if(@ARGV != 3) {
    print "perl EVM_summary.pl Genome Input Output \n";
    exit;
}

my ($genome, $input, $output) = @ARGV;
my $in = Bio::SeqIO->new(-file => "$genome", -format => "fasta");
my $genome_length;
while(my $seq = $in->next_seq()) {
    $genome_length += $seq->length;
}
open(STAT, ">$output") || die $!;
open(BEST, $input) || die $!;
my $total_gene_num = 0;
my $total_gene_length = 0;
my $total_exon_num = 0;
my $total_exon_length = 0;
my $total_CDS_num = 0;
my $total_CDS_length = 0;
my $total_mRNA_length = 0;
while(<BEST>) {
    chomp;
    next if(/^$/);
    my @temp = split /\t/;
    if($temp[2] eq 'gene') {
        $total_gene_num++;
        $total_gene_length += $temp[4] - $temp[3] + 1;
    }
    elsif($temp[2] eq 'mRNA') {
        $total_mRNA_length += $temp[4] - $temp[3] + 1;
    }
    elsif($temp[2] eq 'exon') {
        $total_exon_num++;
        $total_exon_length += $temp[4] - $temp[3] + 1;
    }
    elsif($temp[2] eq 'CDS') {
        $total_CDS_num++;
        $total_CDS_length += $temp[4] - $temp[3] + 1;
    }
}
my $Avg_gene_length = int($total_gene_length/$total_gene_num*10)/10;
my $Avg_exon_per_gene = int($total_exon_num/$total_gene_num*10)/10;
my $Avg_exon_length = int($total_exon_length/$total_exon_num*10)/10;
my $avg_Exons_length_with_CDS = int($total_CDS_length/$total_CDS_num*10)/10;
my $intron_num = $total_exon_num - $total_gene_num;
my $intron_len = $total_mRNA_length - $total_exon_length;
my $Avg_intron_length = int($intron_len/$intron_num*10)/10;
my $Avg_CDS_length = int($total_CDS_length/$total_gene_num*10)/10;
my $gene_perc_genome = int($total_gene_length/$genome_length*1000000)/10000;
my $cds_perc_genome = int($total_CDS_length/$genome_length*1000000)/10000;
my $exon_perc_genome = int($total_exon_length/$genome_length*1000000)/10000;
print STAT "Total Genes length:\t$total_gene_length \n";
print STAT "Genes Percentage of genome:\t$gene_perc_genome\%\n";
print STAT "Total Genes Number:\t$total_gene_num \n";
print STAT "Average gene length:\t$Avg_gene_length \n";
print STAT "Total Exons Number:\t$total_exon_num \n";
print STAT "Average Exons Per Gene:\t$Avg_exon_per_gene \n";
print STAT "Total Exons length:\t$total_exon_length \n";
print STAT "Exons Percentage Of genome:\t$exon_perc_genome\%\n";
#print STAT "Total Exons Number with CDS:\t$total_CDS_num \n";
#print STAT "Total Exons length with CDS:\t$avg_Exons_length_with_CDS \n";
print STAT "Average Exons length:\t$Avg_exon_length \n";
print STAT "Average Introns length:\t$Avg_intron_length \n";
print STAT "Total CDSs length:\t$total_CDS_length \n";
print STAT "CDSs Percentage of genome:\t$cds_perc_genome\%\n";
print STAT "Average CDS length:\t$Avg_CDS_length \n";
close STAT;

