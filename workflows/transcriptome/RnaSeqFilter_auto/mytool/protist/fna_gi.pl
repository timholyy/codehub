#!perl -w
use strict;

my $usage=<<"USAGE";;
	Usage:
		perl $0 <gi_file> <GCF*.fna> <odir>

USAGE

if(@ARGV==0){
	die($usage);
}
my $flag=0;
my ($gi_file,$GCF_file,$odir)=@ARGV;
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

	$gi{$ref}=$head;
}
close G;

open (IN,"$GCF_file") or die $!;
open (OUT,">$odir/genome.fa") or die $!;

while (<IN>) {
	chomp;
	if (/^>/) {
		my ($chr,$info)=(split/\s+/,$_,2);
		$chr=~s/>//;
		if ($gi{$chr}) {
			print OUT ">$gi{$chr} $info\n";
		}else{
			print "$chr\n";
			die;
		}
	}else{
		print OUT "$_\n";
	}
}

system("bowtie2-build -f $odir/genome.fa $odir/genome.fa");

