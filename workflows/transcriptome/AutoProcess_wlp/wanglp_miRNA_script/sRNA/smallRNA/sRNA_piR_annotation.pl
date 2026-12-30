#!/usr/bin/perl -w
use strict;

my @begin;
my @end;
my @zhengfu;
my @anno;
my %hb;
my %he;
if (@ARGV != 3) {
	print "perl $0 input database output \n";
	exit;
}
my ($input, $database, $output) = @ARGV;
open (DB, $database) || die $!;
my $count = 0;
while(<DB>){
	chomp;
	my @temp = split(/:/);
	unless (exists $hb{$temp[1]}){
		$hb{$temp[1]} = $count;
	}
	$he{$temp[1]} = $count;
	$begin[$count] = $temp[2];
	$end[$count] = $temp[3];
	if($temp[4] eq "Minus"){
		$zhengfu[$count] = "-";
	}else{ 
		$zhengfu[$count] = "+";
	}
	$anno[$count] = $_;
	$count = $count + 1;
}
close DB;
open (IN, $input) || die $!;
open (OUT, ">$output") || die $!;
while(<IN>){
	chomp;
	my @temp = split(/\t/);
	my $be = $temp[7];
	my $en = $temp[8];
	if (exists $hb{$temp[5]}){
		my $i = $hb{$temp[5]};
		my $j = $he{$temp[5]};
		for (my $k = $i; $k <= $j; $k++){
			if(($temp[10] eq $zhengfu[$k]) && ($begin[$k] <= $be) && ($en <= $end[$k])){
				print OUT "$temp[0]\t$temp[4]\t$temp[5]\t$temp[7]\t$temp[8]\t$temp[10]\t$anno[$k]\n";
			}	
		}
	}
}
close IN;
close OUT;
