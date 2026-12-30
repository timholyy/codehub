#!perl -w
use strict;

my $usage=<<"USAGE";
	usage:
		perl $0 directory <sample1.reads_counts>  <sample2.reads_counts> 
USAGE

die $usage unless(@ARGV>0);
my $dir=shift @ARGV;

my %counts;
my @sample;
my %sum_counts;
foreach my $file(@ARGV){
	chomp($file);
	open F,$file;
	
	$file=~s/.*\///g;
	$file=~s/\..+//g;
	push(@sample,$file);
	while (<F>) {
		next unless(/\d/);
		chomp;
		my @data=split(/\t/,$_);
		$counts{$data[0]}{$file}=$data[1];
		if(exists $sum_counts{$file}) {
			$sum_counts{$file}=$data[1]+$sum_counts{$file};
		}else{
			$sum_counts{$file}=$data[1];
		}
	}
	close F;
	
}

open R,">$dir/Expression.txt";
open R1,">$dir/TPM.txt";
open R2,">$dir/Read_Count.txt";

print R "ID\t".(join(".counts\t",@sample)).".counts\t".(join(".TPM\t",@sample)).".TPM"."\n";
print R1 "ID\t".(join("\t",@sample))."\n";
print R2 "ID\t".(join("\t",@sample))."\n";

foreach my $seq (sort(keys %counts)) {
	my @count=($seq);
	my @TPM;
	foreach my $sample(@sample) {
		if(exists $counts{$seq}{$sample}){
			push @count,$counts{$seq}{$sample};
			push @TPM,$counts{$seq}{$sample}*1000000/$sum_counts{$sample};
		}else{
			push @count,0;
			push @TPM,0;
		}
	}
	print R (join("\t",@count))."\t".(join("\t",@TPM))."\n";
	print R2 (join("\t",@count))."\n";
	print R1 "$seq\t".(join("\t",@TPM))."\n";

}
close R;
close R1;
close R2;
