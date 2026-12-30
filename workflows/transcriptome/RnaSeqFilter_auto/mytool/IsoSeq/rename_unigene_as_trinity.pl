#!/usr/bin/perl-w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path getcwd);
my $BEGIN_TIME=time();

my ($out_dir,$in);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "i:s"=>\$in,
        );
&USAGE unless ($in);
$out_dir||=".";
mkdir $out_dir unless(-d $out_dir);

open IN,$in or die $!;
open UNI,">$out_dir/Unigene.fa";
open TR,">$out_dir/Trinity.fasta";
open RES,">$out_dir/Unigene.complete_id.fa";
local $/=">";
my $i=1;
while(<IN>){
	chomp;
	next if /^$/;
	my ($id,@seq)=split /\n/;
	print UNI ">c$i\_g1\n".join("\n",@seq),"\n";
	print TR ">c$i\_g1_i1\n".join("\n",@seq),"\n";
	print RES ">c$i\_g1 $id\n".join("\n",@seq),"\n";
	$i++;
}
close IN;
close UNI;
close TR;
close RES;

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -i in.fasta [-o outputdir]
Options:
        -i <file>	in.fasta
        -o <dir>        output directory, optional, default ./
        -h|help help

USAGE
        print$usage;
        exit;
}
