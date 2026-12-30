#!perl -w
use strict;

my $usage=<<"USAGE";;
	Usage:
		perl $0 <gi_file> <GCF*.fna>

USAGE

if(@ARGV==0){
	die($usage);
}
my $flag=0;
my ($gi_file,$GCF_file)=@ARGV;
my %gi;
my $i=0;
open G,$gi_file;
while (<G>) {
	chomp;
	next unless(/\S/);
	my ($gi,$ref)=split(/\t/,$_);
	my $head="gi|$gi|ref|$ref|";
	if($gi eq "unknown"){
		$flag=1;
		$i++;
		my $gi_tmp=900000000+$i;
		my $ref_tmp=90000+$i;
		$head="gi|$gi_tmp|ref|NC_$ref_tmp.1| $ref"
	}

	#print "$head\n\n";
	$gi{$ref}=$head;
}
close G;


my $sys="less $GCF_file";
foreach my $ref (keys %gi) {
	if($flag==1){
		$sys.=" | sed 's/$ref\$/$gi{$ref}/g'";
	}else{
		$sys.=" | sed 's/$ref/$gi{$ref}/g'";
	}
}
$sys.=" > genome.fa\nbowtie2-build -f genome.fa genome.fa\n";
print "#Command: \n$sys";
`$sys`;
