#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename);
my $BEGIN_TIME=time();

my ($out_file,$gtf);
GetOptions(
	"help|?" =>\&USAGE,
	"o:s"=>\$out_file,
	"g:s"=>\$gtf,
) or &USAGE;
&USAGE unless ($gtf  and $out_file);

my @heads=("Chromosome","Start Site","End Site","Direction","Length","Gene ID","Name");

open F,$gtf or die $!; 
my %transcript;
my %length;
while (<F>) {
    chomp;
	next if(/^\#/);
    if(/\ttranscript\t/){
        my @line=split/\t/;
        #my ($gene_name)=$line[8]=~/locus_tag \"([^\"]+)\"/ if(/locus_tag \"/);
        my ($transcript_id)=$line[8]=~/transcript_id \"([^\"]+)\"/;
        my ($gene_id)=$line[8]=~/gene_id \"([^\"]+)\"/;
        my $gene_name=$gene_id;
        ($gene_name)=$line[8]=~/gene_name \"([^\"]+)\"/ if(/gene_name \"/);
        ($gene_name)=$line[8]=~/gene \"([^\"]+)\"/ if(/gene \"/);
        $transcript{$transcript_id}{"Gene ID"}=$gene_id;
        $transcript{$transcript_id}{"Chromosome"}=$line[0];
        $transcript{$transcript_id}{"Start Site"}=$line[3];
        $transcript{$transcript_id}{"End Site"}=$line[4];
        $transcript{$transcript_id}{"Direction"}=$line[6];
        $transcript{$transcript_id}{"Name"}=$gene_name;
    }
	next unless(/\texon\t/);
	if(/\texon\t(\d+)\t(\d+).+transcript_id \"([^\"]+)\"/){
		my $start=$1;
		my $end=$2;
		my $transcript_id=$3;
		for my $site($start..$end){
			$length{$transcript_id}{$site}=1;
		}
	}
}
close F;

foreach (sort(keys %length)) {
	my $l=(keys %{$length{$_}});
	$transcript{$_}{"Length"}=$l;
}


open OUT,">$out_file" or die $!;
print OUT join("\t","transcript_id",@heads)."\n";
foreach my $t (sort keys %transcript){
    print OUT join("\t","$t",map { $transcript{$t}{$_} || "-" } @heads ),"\n";
}
close OUT;

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";

sub USAGE {
        my $usage=<<"USAGE";
Usage:perl $0 -g 09_LncRNA/lncRNA.gtf -o 09_LncRNA/lncRNA_Annotation.xls
Options:
	-o <outfile>	output file 
	-g <gtf>	09_LncRNA/lncRNA.gtf 
	-h help

USAGE
        print $usage;
        exit;
}
################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
