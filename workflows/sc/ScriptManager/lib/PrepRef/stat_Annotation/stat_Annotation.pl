#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use ScriptManager;

my ($in,$out);
GetOptions(
        "help|?" =>\&USAGE,
        "i:s"=>\$in,
	"o:s"=>\$out,
);
&USAGE unless ($in && $out);

open IN,$in or die $!;
my %stat;
my $head=<IN>;
die "ERROR:There is no head in $in\n" unless $head=~/Gene ID/;
chomp $head;
my @heads=split "\t",$head;
while (<IN>) {
        chomp;
	my @c=split "\t",$_;
	for (my $i=7;$i < @heads;$i++) {
		next if $heads[$i] eq "eggNOG Class" or $heads[$i] eq "Description";
		$stat{$heads[$i]}++ unless($c[$i] eq '-' );
        }
	$stat{"Ensembl"}++;
}

open OUT,">$out";
print OUT join("\t","Database","Number","Percentage"),"\n";
foreach my $h (keys %stat){
	print OUT join("\t",$h,$stat{$h},int($stat{$h}/$stat{"Ensembl"}*10000)/100),"\n" if $stat{$h}!=0;
}
close OUT;

sub USAGE {
        my $usage=<<"USAGE";
Description: stat annotation of various database in Annotation        
Usage:perl $0 -i input.fa
Options:
        -i <file>       Annotation,forced
	-o <file>	out file,forced
        -h              help
USAGE
        print $usage;
        exit;
}
