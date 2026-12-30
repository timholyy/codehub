#! /usr/bin/perl -w
use strict;
use warnings;

my(@mid, %target);
my $tag;
my $k = "off";
#input tag list
open(HEHE,"<$ARGV[0]") or die $!;
while(<HEHE>){
	$_ =~ s/[\r\n]+//g;
	next unless(/\S/);
	@mid = split(/[\t\s]/, $_);
	$mid[0] =~ s/\>//g;
	$target{$mid[0]} = "ok";
}
close HEHE;

#input fasta
open R,">$ARGV[2]";
open(HEHE,"<$ARGV[1]") or die $!;
while(<HEHE>){
	if($_ =~ /^\>.+/){
		@mid = split(/[\t\s]/, $_);
		$mid[0] =~ s/[\r\n\>]+//g;
		$tag = $mid[0];
		$k = "off";
		if(defined($target{$tag})){
			$k = "on";
		}
		if($k eq "on"){
			print R ">".$tag."\n";
		}
	}
	else{
		if($k eq "on"){
			print R $_;
		}
	}
}
close HEHE;
close R;


