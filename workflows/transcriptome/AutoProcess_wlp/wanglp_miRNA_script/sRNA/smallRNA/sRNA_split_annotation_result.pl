#!/usr/bin/perl
use strict;
use warnings;
my ($map, $all, $type,$out_dir) = @ARGV;
$out_dir=$out_dir || ".";
open IN, "$map"||die $!;
my %h_fh;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	open $h_fh{$t[3]}, ">$out_dir/$t[0]_${type}_annotation.txt"||die $!;
}
close IN;
open IN, "$all" ||die $!;
if($type eq 'all'){
	my $head = <IN>;
	for (keys %h_fh){
        	print {$h_fh{$_}} $head;
	}
}
while(<IN>){
	my @t = split(/_/);
	print {$h_fh{$t[0]}} "$_";
}
for (keys %h_fh){
	close $h_fh{$_};
}	
