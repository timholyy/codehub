#!/usr/bin/perl
use strict;
use warnings;
my ($know_id, $arf,$out_dir) = @ARGV;
$out_dir=$out_dir || ".";
my %h;
my %hh;
unless($know_id eq "none"){
	open IN, "$know_id"||die $!;
	while(<IN>){
		chomp;
		$h{$_} = 1;
	}	
	close IN;
}	
open IN, "$arf"||die $!;
open OUT1, ">$out_dir/mireap.map" ||die $!;
open OUT2, ">$out_dir/mireap.fa" ||die $!;
while(<IN>){
	my @t = split(/\t/);
	unless(exists $h{$t[0]}){
		print OUT1 "$t[0]\t$t[5]\t$t[7]\t$t[8]\t$t[10]\n";
		$t[4] = uc($t[4]);
		if(!exists $hh{$t[0]}){
			my @c = split(/x/, $t[0]);
			print OUT2 ">$t[0] $c[1]\n$t[4]\n";
			$hh{$t[0]} = 1;
		}
	}
}
close IN;
close OUT1;
close OUT2;

