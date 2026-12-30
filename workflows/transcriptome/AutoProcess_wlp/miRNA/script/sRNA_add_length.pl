#!/usr/bin/perl
use strict;
use warnings;

my $flag=$ARGV[2] || "-";
open IN, "$ARGV[0]"||die $!;
open OUT,">$ARGV[1]";
while(1){
	my $l1 = <IN>;
	last if !defined $l1;
	my $l2 = <IN>;
	next if(($l1 ne "-")and($l1=~/^>$flag-/));

	chomp($l2);
	my $l = length $l2;
	$l1 =~ s/>//;
	$l1 = ">" . $l . "_" . $l1;
	print OUT "$l1$l2\n";
}
close IN;
close OUT;
