#!/usr/bin/perl
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use threads;
use Cwd qw(abs_path getcwd);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Data::Dumper;

my $BEGIN_TIME=time();

my($dOut, $n, $bam, $hrds, $prefix);
GetOptions(
	"h|?" =>\&USAGE,
	"o:s"=>\$dOut,
	"n:i"=>\$n,
	"hrds:s"=>\$hrds,
	"bam:s"=>\$bam,
	"prefix:s"=>\$prefix,
) or &USAGE;
&USAGE unless ($bam && $hrds && $prefix);
$n ||= 12;
$dOut ||= ".";
mkdir $dOut unless (-d $dOut);

# read chromosome length from hrds file
my %length;
open HRDS, $hrds or die $!;
while(<HRDS>){
    chomp;
    my ($chr, $len) = (split /\t/)[0,1];
    $chr=~s/>//;
    $len=~s/\/len=//;
    $length{$chr}=$len;
}
close HRDS;

# sort chromosome by length in descending order
my @sortedChr = sort{ $length{$b}<=>$length{$a} } keys %length;

# open file handlers and averagely assign chromosomes to handlers 
my (%handler, @handler);
my $i = 0;
foreach my $chr ( @sortedChr ){
	my $remainder = $i % $n;	
	if($i < $n){
		open my $h, " | $PATH_IN_ENV->{'samtools'} view -Sb >$dOut/$prefix.$remainder.bam";
		push @handler, $h;
	}
	$handler{$chr} = $handler[$remainder];
	$i++;
}

# split reads in bam to different files by which chromosome the read aligns
open BAM,"$PATH_IN_ENV->{'samtools'} view -h $bam |" || die $!;
while(<BAM>){
	# print head to all split bam files
	if(/^@/){
		my $line = $_;
		map { $_->print($line) } @handler;
		next;
	}

	my $chr = (split /\t/)[2];
	next if $chr eq "*"; # skip the unmapped reads
	$handler{$chr}->print($_);  
}

map { close $_ } @handler;

sub USAGE {
	my $usage=<<"USAGE";
Usage:perl $0 -bam in.bam -prefix outbam_prefix -n 10 -hrds hrds.txt -o outdir
Options:
	-bam <file>	bam file,forced
	-o <dir>	output directory, optional, default ./
	-n <num>	split file number, optional, default 10
	-hrds <file>	hrds file,forced
	-prefix <file>	prefix of out bam files, forced
	-h	help

USAGE
	print $usage;
	exit;
}
