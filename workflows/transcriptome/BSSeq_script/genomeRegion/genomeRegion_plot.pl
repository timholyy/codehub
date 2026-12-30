#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::ArgParse;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Switch;
use JSON;
use YAML::XS;

my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
 
my $arguments = Getopt::ArgParse->new_parser(
		description => 'This is a program,atuo link rawdata with its real sampleID',
		epilog      => 'Support samples with two or more sequence data, which will exist in result txt with multiple lines ',
);

$arguments -> add_arg('--indir', '-i', required => 1, type => "Scalar", help => "directory store input file");
$arguments -> add_arg('--outdir', '-o', required => 1, type => "Scalar", help => "directory to output");

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
my $inDir=$opt->indir;
my $outDir=$opt->outdir;

my @files=glob("$inDir/*stat");


open OUT,">$outDir/total.stat.txt";
print OUT join("\t","sampleID","region","context","mDepth","nmDepth","percent"),"\n";
foreach my $file (sort @files) {
	my ($sample,$region)=$file=~/([^\/]+)\.([^\/]+)\.stat$/;
	open TMP,$file or die $!;
	while (<TMP>) {
		print OUT join("\t",$sample,$region,$_);
	}
	close TMP;
}
close OUT;

`Rscript $Bin/genomeRegion_plot.r  $outDir/total.stat.txt  $outDir `;





#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

