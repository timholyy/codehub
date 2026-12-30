#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use ScriptManager;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($tmp, $anno, $out);
GetOptions(
	"help|?" =>\&USAGE,
	"tmp:s"=>\$tmp,
	"anno:s"=>\$anno,
	"o:s"=>\$out,
);
&USAGE unless ($tmp && $anno && $out);

open TMP, $tmp or die $!;
my %hash;
while(<TMP>){
	chomp;
	my @c = split /\t/;
	$hash{$c[0]} = $_;
}
close TMP;

open ANNO, $anno or die $!;
open OUT, ">$out";
print OUT join("\t", "Transcript_id", "Position","Reference_transcript_id", "Class_code", "GO", "KEGG", "eggNOG", "eggNOG_Category", "Swissprot", "NR"), "\n";
while(<ANNO>){
	next if /^Unigene ID/;
	chomp;
	my @c = split /\t/;
	my $trans_id = shift @c;
	shift @c; # discard "Length" column in Annotation.result.xls
	
	print OUT join("\t", $hash{$trans_id}, @c), "\n";
}
close ANNO;
close OUT;

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -tmp newTranscript.tmp -anno Annotation.xls -o newTranscript.Annotation.xls
Options:
        -tmp <file>	newTranscript.tmp, forced
	-anno <file>	Annotation.xls, forced
        -o <file>	newTranscript.Annotation.xls, forced
        -h|help         help
USAGE
        print $usage;
        exit;
}
