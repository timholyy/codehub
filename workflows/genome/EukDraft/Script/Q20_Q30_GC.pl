#!perl -w
use strict;
if(@ARGV < 3) {
    print "perl Q20_Q30_GC.pl 33_or_64 Output Read_list \n";
    exit;
}
my ($qformat, $output, @reads) = @ARGV;
my $gc = 0;
my $total_atcg = 0;
my $n = 0;
my $total_base = 0;
my %quals;
my $read_num = 0;
foreach my $file(@reads) {
    if($file =~ /.*gz$/) {
        open(IN, "cat $file | gzip -d |") || die $!;
    }
    else {
        open(IN, $file) || die $!;
    }
    while(1) {
        my $seq_name = <IN>;
        my $seq      = <IN>;
        my $plus     = <IN>;
        my $qual     = <IN>;
        last if(!defined($seq_name));
        chomp($seq_name, $seq, $plus, $qual);
        $read_num++;
        $total_base += length($seq);
        $total_atcg += ($seq=~ tr/atcgATCG/atcgATCG/);
        $gc         += ($seq=~ tr/cgCG/cgCG/);
        $n          += ($seq=~ tr/nN/nN/); 
        my @quals = split //, $qual;
        foreach my $q(@quals) {
            $quals{$q}++;
        }
    }
}
my $n_rate = int($n/$total_base*100000000)/1000000;
my $gc_content = int($gc/$total_atcg * 10000)/100;
my $Q20;
my $Q30;
foreach (sort keys %quals) {
    if((ord($_) - $qformat) >= 20) {
        $Q20 += $quals{$_};
    }
    if((ord($_) - $qformat) >= 30) {   
        $Q30 += $quals{$_};
    }    
}
my $Q20_rate = int($Q20/$total_base*10000)/100;
my $Q30_rate = int($Q30/$total_base*10000)/100;
my $avg_read_len = int($total_base/$read_num *100)/100;
open(OUT, ">$output") || die $!;
print OUT "Sample_Name\tRead_Num\tTotal_base\tN_rate\tGC_Content\tQ20_rate\tQ30_rate\tAverage_Read_Num\tN_num\tGC_Num\tQ20_Num\tQ30_Num\n";
print OUT "$output\t$read_num\t$total_base\t$n_rate\t$gc_content\t$Q20_rate\t$Q30_rate\t$avg_read_len\t$n\t$gc\t$Q20\t$Q30\n";
close OUT;
