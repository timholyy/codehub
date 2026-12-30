#!/usr/bin/perl
use strict;
use warnings;

sub by_chr {
	my @ta = split(/\t/,$a);
	my @tb = split(/\t/,$b);
	if($ta[0] gt $tb[0]){
		1
	}elsif($ta[0] lt $tb[0]){
		-1
	}else{
		if($ta[1] > $tb[1]){
			1
		}elsif($ta[1] < $tb[1]){
			-1
		}else{
			if($ta[2] > $tb[2]){
				1
			}elsif($ta[2] < $tb[2]){
				-1
			}else{
				0
			}
		}
	}
}
open IN, "$ARGV[0]" || die $!;
my @id = <IN>;
my @out = sort by_chr @id;
print @out;
