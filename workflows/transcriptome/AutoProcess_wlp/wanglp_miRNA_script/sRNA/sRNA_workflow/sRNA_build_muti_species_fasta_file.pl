#!/usr/bin/perl
use strict;
use warnings;

my %h;
for (@ARGV){
	open IN, "$_"||die $!;
	my($seq,$label);
	while(1){
		$label = <IN>;
		last if(!defined $label);
		$seq = <IN>;
		chomp $label;
		chomp $seq;
		if(exists $h{$seq}){
			$label =~ s/>//;
			$h{$seq} .= ";$label";
		}else{
			$h{$seq} = $label;
		}
	}
	close IN;
}
for (keys %h){
	print "$h{$_}\n$_\n";
}
