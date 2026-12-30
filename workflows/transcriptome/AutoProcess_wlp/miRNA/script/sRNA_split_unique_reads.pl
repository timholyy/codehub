#!/usr/bin/perl
use strict;
use warnings;
my ($map, $all,$out_dir) = @ARGV;
open IN, "$map"||die $!;
my %h_fh;
my ($l1,$l2);
while(<IN>){
	chomp;
	my @t = split(/\t/);
	open $h_fh{$t[3]}, ">$out_dir/$t[0]_unique.fa"||die $!;
}
close IN;
open IN, "$all" ||die $!;
while(1){
	$l1 = <IN>;
	unless(defined($l1)){
		last;
	}
	$l2 = <IN>;
	my @t = split(/_/, $l1);
	$t[0] =~ s/>//;
	my $id = $t[0];
	print {$h_fh{$id}} "$l1$l2" if(exists $h_fh{$id});
}
for (keys %h_fh){
	close $h_fh{$_};
}	
