#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use FindBin qw($Bin $Script);
use File::Basename;
#use XML::Simple;
use Data::Dumper;
use ScriptManager;

my ($fasta,$out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "fasta:s"=>\$fasta,
);
&USAGE unless (@ARGV && $fasta);
$out_dir||=".";
mkdir $out_dir unless -d $out_dir;

local $/=">";
open FA,$fasta or die $!;
my $count=1;
my %fasta;
while(<FA>){
	chomp;
	next if /^$/;
	my ($id,@seq)=split /\n/;
	$fasta{$id}{"count"}=$count;
	$fasta{$id}{"fasta"}=">$id\n".join("\n",@seq)."\n";
	$count++;
}
close FA;

open OUT,">$out_dir/reconstruct.xml";
foreach my $i (0..$#ARGV){
	open IN,$ARGV[$i] or die $!;
	local $/="<BlastOutput_iterations>\n";
	my $outlook=<IN>;
	print OUT $outlook if $i==0;
	local $/="</Iteration>\n";
	while(<IN>){
		next unless /<\/Iteration>/;
		last if /<\/BlastOutput_iterations>/;
		my ($Iteration_query_def)=$_=~/<Iteration_query-def>(.+)<\/Iteration_query-def>/;
		unless($fasta{$Iteration_query_def}{"xml"}){
			s/<Iteration_iter-num>\d+<\/Iteration_iter-num>/<Iteration_iter-num>$fasta{$Iteration_query_def}{"count"}<\/Iteration_iter-num>/;
			s/<Iteration_query-ID>Query_\d+<\/Iteration_query-ID>/<Iteration_query-ID>Query_$fasta{$Iteration_query_def}{"count"}<\/Iteration_query-ID>/;
			print OUT $_;
			$fasta{$Iteration_query_def}{"xml"}=1;
		}
	}
	close IN;
}
print OUT "</BlastOutput_iterations>\n</BlastOutput>\n";
close OUT;

my @no_xml= grep {! $fasta{$_}{"xml"} } keys %fasta;
if(@no_xml){
	open OUT, ">$out_dir/no_result.fa";
	map {print OUT $fasta{$_}{"fasta"} } @no_xml;
}
close OUT;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 blast1.xml blast2.xml -o out_dir -fasta query.fasta
Description:reconstruct blast xml and print sequences without blast result
Options:
        -o <dir>	out dir, optional, default "./"
        -fasta <file>	query fasta file,forced
        -h|help help
USAGE
        print$usage;
        exit;
}
