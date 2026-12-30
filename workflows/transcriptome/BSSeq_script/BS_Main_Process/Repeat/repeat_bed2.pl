#!/usr/bin/perl
use strict;
use warnings;

my ($repeat_feature,$repeat_consensus,$seq_region,$out) = @ARGV;
my %h_consensus;
my %h_region;

if($repeat_consensus=~/gz$/){
	open IN, "gunzip -dc $repeat_consensus|"||die $!;
}else{
	open IN, "$repeat_consensus"||die $!;
}
while(<IN>){
	my @t = split(/\t/);
	$h_consensus{$t[0]} = "$t[1]\t$t[2]\t$t[3]";
}
close IN;

if($seq_region=~/gz$/){
	open IN, "gunzip -dc $seq_region|"||die $!;
}else{
	open IN, "$seq_region"||die $!;
}
while(<IN>){
	my @t = split(/\t/);
	$h_region{$t[0]} = $t[1];
}
close IN;

if($repeat_feature=~/gz$/){
	open IN, "gunzip -dc $repeat_feature|"||die $!;
}else{
	open IN, "$repeat_feature"||die $!;
}
open OUT, ">$out"||die $!;
while(<IN>){
	my @t = split(/\t/);
	next if ($h_consensus{$t[7]} eq "Centromere");
	next if ($t[4] eq '0');
	if($t[4] eq '0'){
		$t[4] = '.';
	}
	if($t[4] eq '1'){
		$t[4] = '+';
	}
	if($t[4] eq '-1'){
		$t[4] = '-';
	}
	print OUT "$h_region{$t[1]}\t$t[2]\t$t[3]\t$h_consensus{$t[7]}\t0\t$t[4]\n";
}
close IN;
close OUT;

