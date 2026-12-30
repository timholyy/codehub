#!/usr/bin/perl -w
use strict;
use ScriptManager;

my $usage=<<"USAGE";
        usage:
                perl $0 <vvi.circRNA_exp.txt>  <circRNA_TPM.txt>
USAGE

die $usage unless(@ARGV>0);
my $exp_file=$ARGV[0];
my $out=$ARGV[1];

my %count;
my %sum_counts;
my @head;
open F,$exp_file;
while (<F>) {
	next unless(/\S/);
	chomp;
	if(/^CircRNA_ID/){
		@head=split(/\t/,$_);
	}elsif(/^ID/){
		@head=split(/\t/,$_);
	}else{
		my @d=split(/\t/,$_);
		for ( my $i=1; $i<scalar(@d); $i++ ) {
			$count{$d[0]}{$head[$i]}=$d[$i];
			$sum_counts{$head[$i]}+=$d[$i];
		}
	}

}
close F;


open R1,">$out";
print R1 (join("\t",@head))."\n";
foreach my $ID  (sort(keys %count)) {
    my @TPM=($ID);
	foreach my $sample (@head) {
		next if($sample eq "CircRNA_ID");
		next if($sample eq "ID");
		if(exists $count{$ID}{$sample}){
			push @TPM,$count{$ID}{$sample}*1000000/$sum_counts{$sample};
		}else{
			 push @TPM,0;
		}
	}
	 print R1 (join("\t",@TPM))."\n";
}
close R1;
