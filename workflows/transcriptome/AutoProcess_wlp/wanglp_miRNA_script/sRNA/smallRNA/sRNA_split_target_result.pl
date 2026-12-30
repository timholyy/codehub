#!/usr/bin/perl
use strict;
use warnings;

my($mir_id, $psRNA) = @ARGV;
my %h;
open IN, "$mir_id"||die $!;
while(<IN>){
	chomp;
	#my @d=split(/\t/,$_);
	#$d[1]=~s/\.[0-9]+$//g;
	#my $term=join("\t",$_);
	$h{$_} = 1;
}
close IN;
open IN, "$psRNA"||die $!;
while(<IN>){
	chomp;
	my @d = split(/\t/);
	$d[1]=~s/\.[0-9]+$//g;
	my $term=join("\t",@d);
	if(exists $h{$d[0]}){
		print $term."\n";
	}
}
close IN;
