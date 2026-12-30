#!/usr/bin/perl -w
use strict;

my $annot85 = shift @ARGV;
my $annot75 = shift @ARGV;

my %hash;
open my $fh1, $annot85 or die;
while (<$fh1>) {
	chomp;
	my @array = split /\t/, $_;
	next if ($array[1] =~ /^EC/);	
	push @{$hash{$array[0]}}, $array[1];

}
close $fh1;

my %hash_two;
open my $fh2, $annot75 or die;
while (<$fh2>) {
	chomp;
	my @array = split /\t/, $_;
	if ($hash{$array[0]}) {
		next;
	}
	push @{$hash_two{$array[0]}}, $array[1];
}
close $fh2;

map{
	my $proid = $_;
	foreach my $goid (@{$hash{$proid}}) {
		print "$proid\t$goid\n";
	}
}sort keys %hash;

map{
	my $proid = $_;
	foreach my $goid (@{$hash_two{$proid}}) {
		print "$proid\t$goid\n";
	}
}sort keys %hash_two;