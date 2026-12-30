#!perl -w
use strict;
my $usage=<<"USAGE";
   Usage: 
     perl $0 <perl_bowtie_summary> <out>
		<perl_bowtie_summary>: design/perl_bowtie_summary
		<out>:  Bowtie2_RNASeq_Map.txt

USAGE
die $usage if(@ARGV==0);
my ($config_file,$out)=@ARGV;


my @files;
my %count;
open F,"$config_file";
while (<F>) {
	next if(/^\#/);
	next unless(/\S/);
	chomp;
	my $file=$_;
	push @files, $file;
	open SF,$file;
	while (<SF>) {
		chomp;
		$file=~s/.bt2_secondpass.*//g;
		$file=~s/.*\///g;
		$file=~s/.*\///g;
		my ($Anchors_Reads,$unmap,$unmap_ratio,$uniq,$uniq_ratio,$multiple,$multiple_ratio);
		if(/^(\d+) reads; of these/){
			$Anchors_Reads=$1;
			$count{$file}{Anchors_Reads}=$Anchors_Reads;
		}elsif(/^    (\d+) \(([0-9\.]+)\%\) aligned 0 times/){
			$unmap=$1;
			$unmap_ratio=$2;
			$count{$file}{unmap}=$unmap;
			$count{$file}{unmap_ratio}=$unmap_ratio;
		}elsif(/^    (\d+) \(([0-9\.]+)%\) aligned exactly 1 time/){
			$uniq=$1;
			$uniq_ratio=$2;
			$count{$file}{uniq}=$uniq;
			$count{$file}{uniq_ratio}=$uniq_ratio;
		}elsif(/^    (\d+) \(([0-9\.]+)%\) aligned >1 times/){
			$multiple=$1;
			$multiple_ratio=$2;
			$count{$file}{multiple}=$multiple;
			$count{$file}{multiple_ratio}=$multiple_ratio;
		}
	}
	close SF;
}
close F;

open R,">$out";
print R "Sample	Anchors Reads	Map Reads	Map Reads (%)	Unique Reads	Unique Reads (%)	Multiple Reads	Multiple Reads (%)\n";
for my $file (@files) {
		$file=~s/.bt2_secondpass.*//g;
		$file=~s/.*\///g;
		my $map=$count{$file}{uniq}+$count{$file}{multiple};
		my $map_ratio=$count{$file}{uniq_ratio}+$count{$file}{multiple_ratio};
		print R "$file	$count{$file}{Anchors_Reads}	$map	$map_ratio	$count{$file}{uniq}	$count{$file}{uniq_ratio}	$count{$file}{multiple}	$count{$file}{multiple_ratio}\n"
}
close R;
