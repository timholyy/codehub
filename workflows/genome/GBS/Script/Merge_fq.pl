#!perl -w
use strict;

if(@ARGV != 3)  {
    print "perl prefix.pl input1 input2  output \n";
    exit;
}
my($in1, $in2,  $output) = @ARGV;
my $length_cut = 50;
open(IN1, "cat $in1|gzip -d |") || die $!;
open(IN2, "cat $in2|gzip -d |") || die $!;
open(OUT, ">>$output") || die $!;
my $count = 0;

while(1)  {
    
    my $in1_name = <IN1>;
    my $in1_seq  = <IN1>;   
    my $in1_plus = <IN1>;
    my $in1_qual = <IN1>;
    my $in2_name = <IN2>;
    my $in2_seq  = <IN2>;   
    my $in2_plus = <IN2>;
    my $in2_qual = <IN2>;

    if(!defined($in1_name))  {
        last;
    } 
    chomp($in1_name);
    chomp($in1_seq);
    chomp($in1_plus);
    chomp($in1_qual);
    chomp($in2_name);
    chomp($in2_seq);
    chomp($in2_plus);
    chomp($in2_qual);

    if(length($in1_seq) >= $length_cut && length($in2_seq) >= $length_cut)  {
        print OUT $in1_name, "\n";
        print OUT $in1_seq, "\n";
        print OUT $in1_plus, "\n";
        print OUT $in1_qual, "\n";
        print OUT $in2_name, "\n";
        print OUT $in2_seq, "\n";
        print OUT $in2_plus, "\n";
        print OUT $in2_qual, "\n";
    }
}
close IN1;
close IN2;
close OUT;

