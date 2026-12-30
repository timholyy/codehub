#!/usr/bin/perl
use strict;
use warnings;

my ($fa, $known_miR, $ncR, $output) = @ARGV;
my %all;

print "[START] $0\n--------------------------------------------\n";
print "[Process] file: $fa \n            From ".localtime()." ";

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
print " ----------  to ".localtime()."\n\n";

print "[Process] file: $known_miR \n            From ".localtime()."";
open IN, $known_miR||die $!;
my $head = <IN>;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	if(exists $all{$t[0]}){
		$all{$t[0]}{"known_miR"} = 1;
	}
}
close IN;
print " ----------  to ".localtime()."\n\n";

print "[Process] file: $ncR \n            From ".localtime()."\n";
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
print " ----------  to ".localtime()."\n\n";

print "[Output] file: $output \n            From ".localtime()."\n";
open OUT, ">$output"||die $!;
print OUT "ID\tseq\tknown miRNA\trRNA\ttRNA\tsnRNA\tsnoRNA\tconclusion\n";
for my $k (keys %all){
	if(exists $all{$k}{"known_miR"}){
		$all{$k}{"result"} = "known miRNA";
	}elsif(/rRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "rRNA";
	}elsif(/tRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "tRNA";
	}elsif(/snRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "snRNA";
	}elsif(/snoRNA/ ~~ $all{$k}){
		$all{$k}{"result"} = "snoRNA";
	}else{
		$all{$k}{"result"} = "unann";
	}
	print OUT "$k\t$all{$k}{'seq'}\t";
	if (exists $all{$k}{"known_miR"}){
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
	print OUT "$all{$k}{'result'}\n";
}
close OUT;
print " ---------- to ".localtime()."\n\n";
