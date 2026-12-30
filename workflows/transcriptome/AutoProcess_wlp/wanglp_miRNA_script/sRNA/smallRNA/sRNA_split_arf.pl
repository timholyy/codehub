#!/usr/bin/perl
use strict;
use warnings;
my ($map, $all,$out_dir) = @ARGV;
open IN, "$map"||die $!;
my %h_fh;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	open $h_fh{$t[3]}, ">$out_dir/$t[0].arf"||die $!;
}
close IN;
open INN, "$all" ||die $!;
while(<INN>){
	my @t = split(/_/);
	print {$h_fh{$t[0]}} "$_";
}
close INN;
for (keys %h_fh){
	close $h_fh{$_};
}	
