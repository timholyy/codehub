use strict;
use warnings;
open IN, "$ARGV[0]"||die $!;
my %h;
while(<IN>){
	chomp;
	$h{$_} = 1;
}
close IN;
my %pre;
open IN, "$ARGV[1]"||die $!;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	if(exists $h{$t[0]}){
		if(!exists $pre{$t[1]}){
			print "$t[1]\n";
			$pre{$t[1]} = 1;
		}
	}
}
close IN;
