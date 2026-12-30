#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use ScriptManager;

my ($in);
GetOptions(
        "help|?" =>\&USAGE,
        "i:s"=>\$in,
);
&USAGE unless ($in);

open IN,$in or die $!;
$/=">";
my $total;
while (<IN>) {
        chomp;
        next if (/^$/);
        my ($id,@seq)=split /\n/;
        my $seq=join('',@seq);
        $total+=length($seq);
}

print "Total bases: $total\n";

sub USAGE {
        my $usage=<<"USAGE";
Description: stat bases number of sequence in fasta file        
Usage:perl $0 -i input.fa
Options:
        -i <file>       fasta format,forced
        -h              help
USAGE
        print $usage;
        exit;
}
