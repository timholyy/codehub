#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($lnc,$out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "lnc:s"=>\$lnc,
);
&USAGE unless ($lnc && @ARGV);
$out_dir ||= ".";
mkdir $out_dir unless(-d $out_dir);

#get lncRNA id
open LNC,$lnc or die $!;
my %lnc;
while(<LNC>){
        chomp;
        my @c=split /\t/;
        next if $c[2] ne "transcript";
        my ($trans_id)=$c[8]=~/transcript_id \"(\S+)\"/;
	$lnc{$trans_id}=1;
}
close LNC;

foreach my $argv (@ARGV){
	my $name=basename($argv);
	$name=~s/DESeq/lncRNA/;
	open DE,$argv or die $!;
	open OUT,">$out_dir/$name";
	while(<DE>){
		chomp;
		if(/baseMean/){
			print OUT $_."\n";
			next;
		}
		my $id=(split /\t/)[0];
		print OUT $_."\n" if($lnc{$id});
	}
	close DE;
	close OUT;
}

##########################################
#### sub USAGE
###########################################
sub USAGE{
        my $usage=<<"USAGE";
Description:abstract lncRNA DESeq result from all transcript DESeq result
Usage:perl $0 -lnc lncRNA.gtf [-o outdir] transcript_count.sampleA_vs_sampleB.DESeq.DE_results transcript_count.sampleA_vs_sampleC.DESeq.DE_results ...
Options:
        -lnc <file>     lncRNA.gtf, forced
        -o <dir>        outdir, optional, default "./"
        -h|help help
USAGE
        print$usage;
        exit;
}

