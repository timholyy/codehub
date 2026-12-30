#!/usr/bin/perl
use strict;
use warnings;
my ($fq, $adapter, $pre) = @ARGV;
my ($l1,$l2,$l3,$l4);
my $unmatch = $pre . "_adapter_unmatch.fq";
my $match = $pre . "_trimed.fq";
open OUT1, ">$unmatch" ||die $!;
open OUT2, ">$match"||die $!;
open IN,"$fq"||die $!;
while(1){
	$l1 = <IN>;
	if(!defined($l1)){
		last;
	}
	$l2 = <IN>;
	$l3 = <IN>;
	$l4 = <IN>;
	$l1 =~ s/ .*//;
	if($l2 =~ /$adapter/){
		my @t = split(/$adapter/, $l2);
		my $l4_ = substr($l4, 0, length($t[0]));
		print OUT2 "$l1$t[0]\n$l3$l4_\n";
	}else{
		print OUT1 "$l1$l2$l3$l4";
	}
}
close IN;
close OUT1;
close OUT2;
	
