use strict;
use warnings;
my %h;
open IN, "$ARGV[0]"||die $!;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	$h{$t[0]} = $t[1];
}
close IN;
open IN, "$ARGV[1]"||die $!;
my $head = <IN>;
print "Family\t$head";
while(<IN>){
	my @t = split(/\t/);
	next unless(exists $h{$t[1]});
	print "$h{$t[1]}\t$_";
}
close IN;

