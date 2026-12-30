#!/usr/bin/perl-w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path getcwd);
my $BEGIN_TIME=time();

my ($in);
GetOptions(
        "help|h" =>\&USAGE,
        "i:s"=>\$in,
        );
&USAGE unless ($in && @ARGV);

open IN,$in or die $!;
local $/=">";
my %unigene;
while(<IN>){
	chomp;
	next if /^$/;
	my ($id,@seq)=split /\n/;
	my ($name,$origin)=split /\s+/,$id;
	my $origin_id=(split /=/,$origin)[1];
	my $seq=join "\n",@seq;
	$unigene{$name}=$origin_id;
}
close IN;

local $/="\n";
foreach my $argv (@ARGV) {
	`mv $argv $argv.tmp`;
	open TMP,"$argv.tmp" or die $!;
	open OUT,">$argv";
	while(<TMP>){
		chomp;
		my @c=split /\t/;
		if(!$c[0]){
        		print OUT $_."\n";
			next;
		}
		print OUT join("\t",$unigene{$c[0]},@c[1..$#c]),"\n";
	}
	close OUT;
	close TMP;
}

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -i in.fasta unigene.reads_count.xls unigene.fpkm.xls
Options:
        -i <file>	in.fasta
        -h|help help

USAGE
        print$usage;
        exit;
}
