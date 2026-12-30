#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
my $BEGIN_TIME=time();

# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($in,$out_dir);
GetOptions(
	"help|?" =>\&USAGE,
	"o:s"=>\$out_dir,
	"i:s"=>\$in,
) or &USAGE;
&USAGE unless ($in);
$out_dir ||=".";
mkdir $out_dir unless (-d $out_dir);

`$PATH_IN_ENV->{'getorf'} -sequence $in -outseq $out_dir/tmp`;
open TMP,"$out_dir/tmp" or die $!;
$/=">";
my %seq;
while (<TMP>) {
	chomp;
	next if (/^$/);
	my ($id,@seq)=split /\n/,$_;
	my $name=(split /\s+/,$id)[0];
	$name=~s/_\d+$//;
	my $seq=join '',@seq;
	my $len=length $seq;
	$seq{$name}=$seq if(!$seq{$name} or length($seq{$name}) < $len);
}

open IN,$in or die $!;
open OUT,">$out_dir/orf.result" or die $!;
while (<IN>) {
	chomp;
	next if (/^$/);
        my ($id,@seq)=split /\n/,$_;
        my $name=(split /\s+/,$id)[0];
	print OUT ">$name\n",$seq{$name},"\n" if $seq{$name};
}
close IN;
close OUT;

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
sub USAGE {
	my $usage=<<"USAGE";
Usage:perl $0 -i potential_lncRNA.fasta [-o outdir]
Options:
	-i <file>	input file,forced
	-out <file>	outdir,optional,default "./"
	-h		help
USAGE
	print $usage;
	exit;
}
