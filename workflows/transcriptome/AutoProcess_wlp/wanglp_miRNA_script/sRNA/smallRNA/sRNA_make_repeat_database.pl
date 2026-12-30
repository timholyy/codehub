#!/usr/bin/perl
use strict;
use warnings;

my ($repeat_feature,$repeat_consensus,$seq_region,$out) = @ARGV;
my %h_consensus;
my %h_region;

open IN, "$repeat_consensus"||die $!;
while(<IN>){
	my @t = split(/\t/);
	$h_consensus{$t[0]} = $t[3];
}
close IN;

open IN, "$seq_region"||die $!;
while(<IN>){
	my @t = split(/\t/);
	$h_region{$t[0]} = $t[1];
}
close IN;

open IN, "$repeat_feature"||die $!;
open OUT, ">$out"||die $!;
while(<IN>){
	my @t = split(/\t/);
	if($t[4] eq '0'){
		$t[4] = '.';
	}
	if($t[4] eq '1'){
		$t[4] = '+';
	}
	if($t[4] eq '-1'){
		$t[4] = '-';
	}
	print OUT "$h_region{$t[1]}\t$t[2]\t$t[3]\t$t[4]\t$h_consensus{$t[7]}\n";
}
close IN;
close OUT;

