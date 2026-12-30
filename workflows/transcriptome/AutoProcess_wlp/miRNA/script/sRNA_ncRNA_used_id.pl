#!perl -w
use strict;

my $usage=<<"USAGE";
	Usage:
	perl $0 <ncRNA_annotation.txt> <outdir>

USAGE
die $usage if(@ARGV==0);
my ($file,$outdir)=@ARGV;

my %RNA;
open F,$file;
while (<F>) {
	next unless(/\S/);
	chomp;
	my $type;
	my ($seq,$ann)=(split("\t",$_))[0,5];
	if($ann=~/gene_biotype \"([^\"]+)\"/){
		$type=$1;
		$type=~s/Mt_//g;
		$type=~s/mt_//g;
		$type=~s/MT_//g;
	}elsif($ann=~/tRNA/){
		$type="tRNA";
	}else{
		$type="unknown";
	}
	$RNA{$type}{$seq}=1;
}
close F;

foreach my $type (keys %RNA) {
	open R,">$outdir/$type.used_id";
	foreach my $RNA (keys %{$RNA{$type}}) {
		print R "$RNA\n";

	}
	close R;
}
