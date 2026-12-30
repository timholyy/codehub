#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use POSIX;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($in, $out, $cutbases);
GetOptions(
	"help|?" =>\&USAGE,
	"o:s"=>\$out,
	"i:s"=>\$in,
	"cutbases:s"=>\$cutbases,
) or &USAGE;
&USAGE unless ($in && $out && $cutbases);

open IN,"$PATH_IN_ENV->{'samtools'} view $in -h |" or die $!;
open OUT, "| $PATH_IN_ENV->{'samtools'} view -bS > $out";
my $total;
while (<IN>) {
	chomp;
	print OUT $_."\n";
	next if /^@/;
	my @c=split /\t/;
	$total +=length($c[9]);
	last if $total > $cutbases * 10**9;
}
close IN;
close OUT;

print STDOUT "Clean cutbases: $total\n";

######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

sub USAGE {
	my $usage=<<"USAGE";
Description: cut out pacbio bam data
Usage:perl $0 -i in.bam -o out.bam -cutbases 6
Options:
	-i <file>	pacbio data, bam format,forced
	-o <file>	out bam file, forced
	-cutbases <str>	bases number, unit G (1000,000,000), forced
	-h		help
USAGE
	print $usage;
	exit;
}
