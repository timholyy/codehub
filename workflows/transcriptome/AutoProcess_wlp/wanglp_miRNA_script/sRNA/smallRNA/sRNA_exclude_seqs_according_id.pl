#!/usr/bin/perl
use strict;
use warnings;

my($fa, $ex_id, $out) = @ARGV;
my %h;
open IN, "$ex_id"||die $!;
while(<IN>){
	chomp;
	$h{$_} = 1;
}
close IN;

open IN, "$fa"||die $!;
open OUT, ">$out"||die $!;
my @t;
while(1){
	my $l1 = <IN>;
	last if !defined($l1);
	my $l2 = <IN>;
	chomp $l1;
	$l1 =~ s/>//;
	unless (exists $h{$l1}){
		print OUT ">$l1\n$l2";
	}else{
		print ">$l1\n$l2";
	}
}
close IN;
close OUT;
