#!/usr/bin/perl -w

use strict;
use warnings;

die "Usage:perl $0 <file1> <file2> <output>\n"unless (@ARGV==3);
open A,$ARGV[0]||die "can't open file : $! ";
open B,$ARGV[1]||die "can't open file : $! ";
open OUTPUT,">$ARGV[2]";

my %hash_A;
my %hash_B;
print OUTPUT "Protein\tSTRING protein\tProtein_Info\tidentity\tbitscore\n";
while (<A>) {
	chomp;
	my @a=split/\t/;
	my $key_A=$a[0];
	my $whole_A=join("\t",@a[0..$#a]);
	$hash_A{$key_A}=$whole_A;
#		print "$key_A\n";
}

while (<B>){
	chomp;
	my @b=split /\t/;
#	next if(@b < 1);
#    my $KEY_B=$b[1];
	my $key_B=$b[0];
	my $whole_B=join("\t",@b[0..$#b]);
	$hash_B{$key_B}=$whole_B;
#	print "$key_B\n";
#	print "$KEY_B\n";
	if (exists $hash_A{$key_B} ) {
		print OUTPUT "$hash_A{$key_B}\n";
	}else{
	     print OUTPUT "$whole_B\n";
	}
}

