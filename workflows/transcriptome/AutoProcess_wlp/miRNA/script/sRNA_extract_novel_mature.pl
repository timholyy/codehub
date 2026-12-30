#!/usr/bin/perl
use strict;
use warnings;
die("Usage:\n\tperl $0 <*gff> <outdir>\n\n") if(@ARGV==0);

open O,">$ARGV[1]/novel_mature.fa";
open F, "$ARGV[0]"||die $!;
while(<F>){
	chomp;
	next unless(/\S/);
	my ($chr,$s,$type,$start,$end,$f,$strand,$rgb,$att)=split("\t",$_);
	my %attr=split(/[=;]/,$att);
	#map {print $_."\n"}(keys %attr);
	if($type=~/mature/){
		my $id=$attr{ID};
		my $Seq=$attr{Seq};
		print O ">$id\n$Seq\n";
	}
}
close F;
close O;
