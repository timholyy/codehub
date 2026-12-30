#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
my ($in, $out);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out,
        "i:s"=>\$in,
);
&USAGE unless ($in && $ARGV[0] && $out);

open IN,$in or die $!;
my %isoform;
while(<IN>){
	chomp;
	next if /^isoform/;
	$isoform{(split /\t/)[0]}=1;
}
close IN;

open FA,$ARGV[0] or die $!;
local $/=">";
my %unigene;
while(<FA>){
	chomp;
	next if /^$/;
	s/\n$//;
	my ($id,@seq)=split /\n/;
	my ($name,$tama_id)=(split /\s+/,$id)[0,1];
	next unless $isoform{$name};
	my ($gid,$tid)=split /\./,$tama_id;
	my $len=length (join("\n",@seq));
        if( !$unigene{$gid}{"fasta"} or ($unigene{$gid}{"fasta"} && $unigene{$gid}{"len"} < $len )){
                $unigene{$gid}{"len"} = $len;
                $unigene{$gid}{"fasta"}=">$name\n".join("\n",@seq)."\n";
        }
}
close FA;
local $/="\n";

open OUTFA,">$out";
foreach my $id (keys %unigene){
	print OUTFA $unigene{$id}{"fasta"};
}
close OUTFA;

##########################################
## sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -i no_annotation.txt -o novel_unigene.fasta isoform.rep.fa
Description:collect novel isoforms and cluster
Options:
        -i   <file>	no_annotation.txt, result of MatchAnnot, forecd
	-o   <dir>	novel_unigene.fasta, forced
        -h|help         help
USAGE
        print$usage;
        exit;
}
