#!perl -w
use strict;

my $usage=<<"USAGE";
	Usage:
		perl $0 <in> <out>
USAGE

my ($in,$out)=@ARGV;

my ($gene,$start,$end,$strand,$tail5,$step_loop,$tail3);
my $flag=0;
open R,">$out";
print R "Gene	TermStart	TermEnd	Strand	5'tail	5'stem-loop-3'temp	3'tail\n";
open F,$in;
while (<F>) {
	next unless(/\S/);

	if(/^SEQUENCE/){
		$flag=1;
	}
	next if($flag==0);
	if(/^(\S+)\s+/){
		#print $_."\n";
		$gene=$1;
	}elsif(/\s+TERM \d+\s+(\d+)\s+\-\s+(\d+)\s+(\S)\s+/){
		#print $_."\n";
		$start=$1;
		$end=$2;
		$strand=$3;
	}elsif(/^ \s+([A-Z]+)\s+([A-Z-]+\s*[A-Z-]+\s*[A-Z-]+)\s+([A-Z]+)/){
		#print $_."\n";
		$tail5=$1;
		$step_loop=$2;
		$tail3=$3;
		$step_loop=~s/-/\./g;
		$step_loop=~s/ /\-/g;
		print R "$gene	$start	$end	$strand	$tail5	$step_loop	$tail3\n";
		
	}
}
close F;
close R;
