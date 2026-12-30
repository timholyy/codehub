#!/usr/bin/perl
use strict;
use warnings;

my ($fq, $fa) = @ARGV;
my ($l1,$l2,$l3,$l4);
open IN, "$fq"||die $!;
open OUT, ">$fa"||die $!;
while(1){
	$l1 = <IN>;
	last if !defined($l1);
	$l2 = <IN>;
	$l3 = <IN>;
	$l4 = <IN>;
	$l1 =~ s/@/>/;
	print OUT "$l1$l2";
}
close IN;
close OUT;
