#!/usr/bin/perl
use strict;
use warnings;

open FA,"$ARGV[0]"||die $!;
my($l1,$l2,$l3,$done);
$l1 = <FA>;
my @tt = split(/\|/, $l1);
my $l = @tt;
if($l > 1){
	$l1 = $tt[0] . "\n";
}else{
	$l1 = $tt[0];
}
$done = 0;
while(1){
	$l2 = '';
	my $b = 1;
	while(1){
		my $t = <FA>;
		if(!defined $t){
			$done = 1;
			last;
		}
		if($t =~ />/){
			my @tt = split(/\|/, $t);
			my $l = @tt;
			if($l > 1){
				$l3 = $tt[0] . "\n";
			}else{
				$l3 = $tt[0];
			}
			last;
		}
		if($t =~ /unavailable/){
			$b = 0;
		}else{
			$l2 = $l2 . $t;
		}
	}
	if($b == 1) {
		print "$l1$l2";
	}
	$l1 = $l3;
	last if $done == 1;
}
close FA;
		
