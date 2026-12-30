#!/usr/bin/perl -w
use strict;

my $usage=<<"USAGE";
	usage:
		perl $0 <big.txt> <outdir>
USAGE

die $usage if(@ARGV<1);

chomp(my $in=$ARGV[0]);
my $dir=$ARGV[1];

local $/=">";
open F1,$in;

my ($i,$j)=(0,1);
my $term;
while(!eof(F1)) {
	chomp($term=<F1>);
	$term=~s/>//g;
	next unless($term=~/\S/);
	my @data=split(/\n/,$term);	
	my $name=(shift @data);
	$name=~s/\s.*//g;
	my $seq=join("",@data);

	my $i=0;
	open R, ">"."$dir/$name".".fa";
	print R ">".$name."\n";
	while($i<length($seq)){
		my $seq=substr($seq,$i,50);
		$i=$i+50;
		print R "$seq\n";
	}
	close R;
}
#print "\nDone: total $i Iterations splited in $j files\n";
close R;
close F1;
