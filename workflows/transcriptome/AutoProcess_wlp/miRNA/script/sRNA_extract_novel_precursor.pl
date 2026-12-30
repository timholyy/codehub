#!/usr/bin/perl
use strict;
use warnings;

open R,">$ARGV[1]";
open ALN, "$ARGV[0]"||die $!;
while(1){
	my $start = <ALN>;
	last if !defined $start;
	if($start eq "mireap\n"){
		my $line = <ALN>;
		$line = <ALN>;
		my @t = split(/ /, $line);
		print R ">$t[1]\n$t[0]\n";
	}
}
close ALN;
close R;
