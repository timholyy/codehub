#!usr/bin/perl 
use strict;
use warnings;
use File::Basename;

my $in1=shift;
my $in2=shift;

my $out1=basename $in1;
$out1 .=".uniq";
my $out2=basename $in2;
$out2 .=".uniq";
my $out3="./samek.fa";

my %hash;
my $key;

open IN1, $in1 or die $!;
open IN2, $in2 or die $!;
open OUT1, ">$out1" or die $!;
open OUT2, ">$out2" or die $!;
open OUT3, ">$out3" or die $!;

while (<IN1>){
	chomp;
	$hash{$_}=1;
}

while (<IN2>){
	chomp;
	if (exists $hash{$_}){
		print OUT3 "$_\n";
		delete $hash{$_};
	}else{
		print OUT2 "$_\n";
	}
}

foreach $key(sort keys %hash){
	print OUT1 "$key\n";
}


