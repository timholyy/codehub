#!/usr/bin/perl -w
use strict;

my $fasta = shift @ARGV;
my $diff_list = shift @ARGV;

my %hash;
my ($header, $seq);
open my $fh1, $fasta or die;
while(<$fh1>){
	chomp;
	if($_ =~ /^>(.*)/){
		$header = $1;
		$seq = "";
	}else{
		$seq .= $_;
		$hash{$header} = $seq;
	}
}
close $fh1;

open my $fh2, $diff_list or die;
while(<$fh2>){
	chomp;
	if($hash{$_}){
		print ">$_\n$hash{$_}\n";
	}else{
		print "$_\n";
	}
}
close $fh2;