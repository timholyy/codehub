#!/usr/bin/perl
use strict;
use warnings;

my ($fa, $known_miR, $ncR, $novel, $output) = @ARGV;
my %all;
open IN, $fa||die $!;
while(1){
	my $id = <IN>;
	my $seq = <IN>;
	last unless(defined $id);
	chomp $id;
	chomp $seq;
	$id =~ s/>//;
	$all{$id}{"seq"} = $seq;
}
close IN;
open IN, $known_miR||die $!;
my $head = <IN>;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	if(exists $all{$t[0]}){
		$all{$t[0]}{"Known_miR"} = 1;
	}
}
close IN;

open IN, $ncR||die $!;
$head = <IN>;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	my $nc = $t[2];
	if(exists $all{$t[0]}){
		$all{$t[0]}{$nc} = 1;
	}
}
close IN;
open IN, $novel||die $!;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	if(exists $all{$t[0]}){
		$all{$t[0]}{"Novel miRNA"} = 1;
	}
}
open OUT, ">$output"||die $!;
print OUT "ID\tseq\tKnown miRNA\trRNA\ttRNA\tsnRNA\tsnoRNA\tNovel miRNA\tconclusion\n";
for my $k (keys %all){
	if(exists $all{$k}{"Known_miR"}){
		$all{$k}{"result"} = "Known miRNA";
	}elsif(/rRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "rRNA";
	}elsif(/tRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "tRNA";
	}elsif(/snRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "snRNA";
	}elsif(/snoRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "snoRNA";
	}elsif(exists $all{$k}{"Novel miRNA"}){
		$all{$k}{"result"} = "Novel miRNA";
	}else{
		$all{$k}{"result"} = "unknown";
	}
	print OUT "$k\t$all{$k}{'seq'}\t";
	if (exists $all{$k}{"Known_miR"}){
		print OUT "1\t";
	}else{
		print OUT "0\t";
	}
	if (/rRNA/ ~~ $all{$k}){
		print OUT "1\t";
	}else {
		print OUT "0\t";
	}
	if (/tRNA/ ~~ $all{$k}){
		print OUT "1\t";
	}else {
		print OUT "0\t";
	}
	if (/snRNA/ ~~ $all{$k}){
		print OUT "1\t";
	}else {
		print OUT "0\t";
	}
	if (/snoRNA/ ~~ $all{$k}){
		print OUT "1\t";
	}else {
		print OUT "0\t";
	}
	if (exists $all{$k}{"Novel miRNA"}){
		print OUT "1\t";
	}else {
		print OUT "0\t";
	}
	print OUT "$all{$k}{'result'}\n";
}
close OUT;
