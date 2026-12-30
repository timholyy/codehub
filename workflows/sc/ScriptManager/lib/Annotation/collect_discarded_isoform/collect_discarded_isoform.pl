#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
my ($in, $out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "i:s"=>\$in,
);
&USAGE unless ($in && $ARGV[0]);
$out_dir ||=".";
mkdir $out_dir unless -d $out_dir;

open IN,$in or die $!;
my %isoform;
while(<IN>){
	chomp;
	next if /^read_id/;
	my @c=split /\t/;
	if($c[1] eq "unmapped" or $c[2] eq "discarded"){
		$isoform{$c[0]}=1;
	}
}
close IN;

local $/=">";
open OUTFA,">$out_dir/discarded_isoform.fasta";
foreach my $argv (@ARGV){
	open FA,$argv or die $!;
	while(<FA>){
		chomp;
		next if /^$/;
		s/\n$//;
		my ($id,@seq)=split /\n/;
		my ($name,@description)=split /\s+/, $id;
		print OUTFA ">$id\n".join("\n",@seq)."\n" if $isoform{$name};
	}
	close FA;
}
local $/="\n";
close OUTFA;

`$PATH_IN_ENV->{'cd-hit-est'} -i $out_dir/discarded_isoform.fasta -o $out_dir/discarded_unigene.fasta -c 0.95`;

##########################################
## sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -i all_read.txt -o outdir sampleA.fasta sampleB.fasta
Description:collect isoforms discarded by tama and cluster to unigene
Options:
        -i   <file>	all_read.txt, result of tama, forecd
	-o   <dir>	outdir, optional, default "."
        -h|help         help
USAGE
        print$usage;
        exit;
}
