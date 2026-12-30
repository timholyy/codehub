#!perl -w
use strict;

my $usage=<<"USAGE";
	usage:
		perl $0 unmapped.bam sample.anchors.qfa sample_name

USAGE
die $usage if(@ARGV<2);


my $sample=$ARGV[2];

my $out=$sample.".anchors.qfa";
open SAM,"samtools view $ARGV[0]|";
open R,">$ARGV[1]";

while (<SAM>) {
	next unless(/\S/);
	next if(/^@/);
	chomp;
	my @d=split(/\t/,$_);
	my ($name1,$name2);
	if(($d[1]==69)or($d[1]==77)){
		$name1="\@$sample:$d[0]".":1"."_A__$d[9]";
		$name2="\@$sample:$d[0]".":1"."_B";
	}elsif(($d[1]==133)or($d[1]==141)){
		$name1="\@$sample:$d[0]".":2"."_A__$d[9]";
		$name2="\@$sample:$d[0]".":2"."_B";
	}else{
		die " -_- what's this?"
	}
	my $fa1=substr($d[9],0,20);
	my $fq1=substr($d[10],0,20);
	my $len=length($d[9])-20;
	my $fa2=substr($d[9],$len,20);
	my $fq2=substr($d[10],$len,20);
	print R "$name1\n$fa1\n+\n$fq1\n";
	print R "$name2\n$fa2\n+\n$fq2\n";

}
close SAM;
close R;

