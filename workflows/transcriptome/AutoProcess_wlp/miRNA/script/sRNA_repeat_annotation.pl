#!/usr/bin/perl -w
use strict;

my @begin;
my @end;
my @zhengfu;
my @repeat_class;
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
	my @temp = split(/\t/);
	unless (exists $hb{$temp[0]}){
		$hb{$temp[0]} = $count;
	}
	$he{$temp[0]} = $count;
	$begin[$count] = $temp[1];
	$end[$count] = $temp[2];
	$zhengfu[$count] = $temp[3];
	#if($temp[3] eq "1"){
	#	$zhengfu[$count] = "+";
	#}elsif($temp[3] eq "-1"){
	#	$zhengfu[$count] = "-";
	#}else{
	#	$zhengfu[$count] = "0";
	##}
	$repeat_class[$count] = $temp[4];
	$count = $count + 1;
}
close DB;
my %result_unique;
my %result_total;
open (IN, $input) || die $!;
open (OUT, ">$output\_repeat_annotation.txt") || die $!;
while(<IN>){
	chomp;
	my @temp = split(/\t/);
	my $be = $temp[7];
	my $en = $temp[8];
	my @counts = split(/x/, $temp[0]);
	my $cou = $counts[1];
	if (exists $hb{$temp[5]}){
		my $b = $hb{$temp[5]};
		my $e = $he{$temp[5]};
		my $m = $b;
		while($b < $e){
			$m = $b + (($e - $b) / 2);
			if($begin[$m] >= $be){
				$e = $m;
			}else {
				$b = $m + 1;
			}
		}
		while($b < $m && $begin[$m] > $be){
			$m--;
		}
		my $ii;
		if($m - 5 >= $b){
			$ii = $m - 5;
		}else {
			$ii = $b;
		}
		my $jj;
		if($m + 5 <= $e){
			$jj = $m + 5;
		}else{
			$jj = $e;
		}
		my $k;
		for ($k = $ii; $k <= $jj; $k++){
			if(($begin[$k] <= $be) && ($en <= $end[$k]) && (($temp[10] eq $zhengfu[$k]) || ($zhengfu[$k] eq "."))){
				$result_unique{$repeat_class[$k]}++;
				$result_total{$repeat_class[$k]} += $cou;
				print OUT "$temp[0]\t$temp[4]\t$temp[5]\t$temp[7]\t$temp[8]\t$temp[10]\t$repeat_class[$k]\n";
			}
		}
	}
}
close IN;
close OUT;
$input =~ s/\..*//;
open OUT, ">${output}_repeat_type_unique.summary";
for my $key (sort keys %result_unique){
	print OUT "$key\t$result_unique{$key}\n";
}
close OUT;
open OUT, ">${output}_repeat_type_total.summary";
for my $key (sort keys %result_total){
        print OUT "$key\t$result_total{$key}\n";
}
close OUT;
