use strict;
use warnings;
my %seqs;
my %seqs_count;
open IN,"$ARGV[0]"||die $!;
my($l1,$l2);
while(1){
	$l1 = <IN>;
	last if !defined $l1;
	chomp $l1;
	$l1 =~ s/>//;
	my @t = split(/x/, $l1);
	$l2 = <IN>;
	chomp $l2;
	$seqs{$l1} = $l2;
	if(exists $seqs_count{$l2}){
		$seqs_count{$l2} = $seqs_count{$l2} + $t[1];
	}else{
		$seqs_count{$l2} = $t[1];
	}
}
close IN;
open IN, "$ARGV[1]"||die $!;
my %id;
while(<IN>){
	my @t = split(/\t/);
	if(exists $id{$t[1]}){
		$id{$t[1]} = $id{$t[1]} . ';' . $t[0];
	}else{
		$id{$t[1]} = $t[0];
	}
}
close IN;
open IN, "$ARGV[2]"||die $!;
my $head = <IN>;
print "rep seq\t$head";
while(<IN>){
	my @t = split(/\t/);
	my @label = split(/;/, $id{$t[0]});
	my $count = 0;
	my $result;
	for (@label){
		if($count < $seqs_count{$seqs{$_}}){
			$result = $seqs{$_};
			$count = $seqs_count{$seqs{$_}};
		}
	}
	print "$result\t$_"
}
close IN;
