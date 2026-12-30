#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;

my $in=shift;
my $out=shift;

open IN, $in or die $!;
open OUT, ">$out" or die $!;

while (my $line=<IN>){
	if ($line =~ /^>\b1\b/g){
		my $seq = <IN>;
		print OUT $seq;
	}
}
close IN;
close OUT;
