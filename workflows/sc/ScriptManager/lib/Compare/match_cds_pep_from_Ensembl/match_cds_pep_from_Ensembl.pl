#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use ScriptManager;
my $BEGIN_TIME=time();

my ($out_dir,$cds,$pep,$from_gtf);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "cds:s"=>\$cds,
        "pep:s"=>\$pep,
	"from_gtf"=>\$from_gtf,
        );
&USAGE unless ($cds && $pep);
$out_dir||=".";
mkdir $out_dir unless(-d $out_dir);

open CDS,$cds or die $!;
my %cds;
local $/=">";
while(<CDS>) {
	chomp;
	next if /^$/;
	my ($id, @seq)=split /\n/;
	my $gene;
	unless($from_gtf){
		($gene)=$id=~/gene:(\S+)/;
	}else{
		($gene)=$id=~/gene=(\S+)/;
	}
	$cds{$gene} = join("",@seq) if(!$cds{$gene} or length($cds{$gene}) < length(join("",@seq)));
}
close CDS;

open PEP,$pep or die $!;
my %pep;
while(<PEP>) {
	chomp;
	next if /^$/;
	my ($id,@seq)=split /\n/;
	my $gene;
        unless($from_gtf){
                ($gene)=$id=~/gene:(\S+)/;
        }else{
                ($gene)=$id=~/gene=(\S+)/;
        }
        $pep{$gene} = join("",@seq) if(!$pep{$gene} or length($pep{$gene}) < length(join("",@seq)));
}
close PEP;
local $/="\n";

open OUT_CDS,">$out_dir/cds.fa";
open OUT_PEP,">$out_dir/pep.fa";
foreach my $gene (keys %cds){
	if($pep{$gene}){
		print OUT_CDS ">$gene\n$cds{$gene}\n";
		print OUT_PEP ">$gene\n$pep{$gene}\n";
	}
}
close OUT_CDS;
close OUT_PEP;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -cds cds.fa -pep pep.fa [-o outputdir]
Description:find same gene id for cds and pep from Ensembl,and write to new file
Options:
        -cds <file>	cds fasta
        -o <dir>	output directory,optional,default "."
        -pep <file>	protein fasta
        -h|help help

USAGE
        print$usage;
        exit;
}
