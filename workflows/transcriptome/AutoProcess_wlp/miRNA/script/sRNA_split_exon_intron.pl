#!perl -w
use strict;

my $usage=<<"USAGE";
	Usage:
		perl $0 <exon_ann> <gene_ann> <out>

USAGE

die $usage if(@ARGV==0);

my ($exon_ann,$gene_ann,$out)=@ARGV;

print "[READ] $exon_ann at ".localtime()." \n";
my (%exon,%gene);
open E,$exon_ann;
while (<E>) {
	next unless(/\S/);
	chomp;
	my ($mid,$eid)=(split("\t",$_))[0,5];
	$exon{$mid}{$_}=1;
	
}
close E;

print "[READ] $gene_ann at ".localtime()." \n";
my %out;
open E,$gene_ann;
while (<E>) {
	next unless(/\S/);
	chomp;
	my ($mid,$gid)=(split("\t",$_))[0,5];
	my $count=$mid;
	$count=~s/.*_x//g;
	if(exists $exon{$mid}){
		foreach my $info (keys %{$exon{$mid}}) {
			$out{$mid}{exon}{$count}{"$info\tintron"}=1;

		}
	}else{
		$out{$mid}{intron}{$count}{"$_\texon"}=1;

	}

}
close E;

open RE,">$out/exon.used_id";
open RI,">$out/intron.used_id";

print "[OUT] exon_intron_annotation.txt and used_id at ".localtime()." \n";
open R,">$out/exon_intron_annotation.txt";
my %count;
my ($exon_uniq,$exon_total);
my ($intron_uniq,$intron_total);
foreach my $mid(sort(keys %out)){
	print RE "$mid\n" if(exists $out{$mid}{exon});
	print RI "$mid\n" if(exists $out{$mid}{intron});
	my $sample=$1 if($mid=~/^(.*)_\d+_x\d+$/);
	foreach my $type ("exon","intron") {
		foreach my $count (keys %{$out{$mid}{$type}}) {
			if($type eq "exon"){
				$exon_uniq++;
				$exon_total+=$count;
				$count{$sample}{exon_uniq}++;
				$count{$sample}{exon_total}+=$count;
			}
			if($type eq "intron"){
				$intron_uniq++;
				$intron_total+=$count;
				$count{$sample}{intron_uniq}++;
				$count{$sample}{intron_total}+=$count;
			}
 			foreach my $info (keys %{$out{$mid}{$type}{$count}}) {
				print R "$info\n";
			}
		}

	}
}
close R;
close RE;
close RI;

print "[OUT] exon_intron_annotation.summary at ".localtime()." \n";
open R,">$out/exon_intron_annotation.summary";
print R "Sample	ExonUniq	ExonTotal	IntronUniq	IntronTotal\n";
my @sample=(sort(keys %count));
foreach my $sample (@sample) {
	my $ExonUniq=($count{$sample}{exon_uniq});
	my $ExonTotal=($count{$sample}{exon_total});
	my $IntronUniq=($count{$sample}{intron_uniq});
	my $IntronTotal=($count{$sample}{intron_total});
	print R "$sample	$ExonUniq	$ExonTotal	$IntronUniq	$IntronTotal\n";
}
print R "Total	$exon_uniq	$exon_total	$intron_uniq	$intron_total\n";
close R;
