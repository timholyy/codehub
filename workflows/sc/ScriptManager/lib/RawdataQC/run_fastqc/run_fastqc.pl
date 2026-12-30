#!/usr/bin/perl -w
use ScriptManager;
use strict;
use warnings;
use Getopt::Long;
use threads;
use File::Basename qw(basename dirname);

my ($out_dir, $r, $t);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
	"r"=>\$r,
	"t:i" =>\$t
);
&USAGE unless (@ARGV);
$out_dir||=".";
mkdir $out_dir unless(-d $out_dir);
$t ||= 10;

my @threads;
my $i = 0;
foreach my $file (@ARGV) {
	next unless($file=~/fastq|fq/);

	$i++;
	push @threads, threads->create( sub { 
		#run fastqc
		`fastqc --extract -o $out_dir $file`;

		$file=basename($file);
		$file=~s/\.gz$//g;
		$file=~s/\.fq$//g;
		$file=~s/\.fastq$//g;
		#`unzip $out_dir/$file\_fastqc.zip -d $out_dir`;
		#`mv $out_dir/$file\_fastqc/Images/per_base_quality.png $out_dir/$file\_fastqc/Images/per_base_sequence_content.png $out_dir/$file\_fastqc/Images/per_sequence_quality.png $out_dir/$file\_fastqc/`;
		#`rm -r $out_dir/$file\_fastqc/Images $out_dir/$file\_fastqc/fastqc* $out_dir/$file\_fastqc/summary.txt $out_dir/$file\_fastqc/Icons`;
		`rm -r $out_dir/$file\_fastqc.html $out_dir/$file\_fastqc.zip` unless($r);
	} );
	if($i == $t ){
		map { $_->join() } @threads; #block this queue until all threads in @threads done
		$i = 0;
		@threads = ();	
	}
}
map { $_->join() } @threads; 

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 sampleA.fastq sampleB.fastq.gz sampleC.fq sampleD.fq.gz [-o outputdir -r -t 10]
Options:
	-o <dir>	output directory, optional, default ./
	-r <bool>	reserve fastqc origin result, optional
	-t <int>	max thread number, should not exceed the max number of fastq.gz file, default 10
	-h|help help

USAGE
        print$usage;
        exit;
}
