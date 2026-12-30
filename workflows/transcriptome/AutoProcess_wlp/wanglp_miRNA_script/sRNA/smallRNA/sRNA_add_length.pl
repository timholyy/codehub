#!/usr/bin/perl
use strict;
use warnings;

open IN, "$ARGV[0]"||die $!;
while(1){
	my $l1 = <IN>;
	last if !defined $l1;
	my $l2 = <IN>;
	chomp($l2);
	my $l = length $l2;
	$l1 =~ s/>//;
	$l1 = ">" . $l . "_" . $l1;
	print "$l1$l2\n";
}
close IN;
