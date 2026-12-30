#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use Cwd;
use Cwd 'abs_path';
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads;
my $BEGIN_TIME=time();
my $version="1.0.0";


# GetOptions

my ($indir,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$indir,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless ($indir);
#######################################################################################
#Main
#######################################################################################

my @files=glob "$indir/*network.txt";
for my $file (@files) {
	my $filename=basename $file;
	my ($pair)=$filename=~/(.*).network.txt/;
	if (!-f "$indir/$pair.network.png") {
		open (IN,"$file") or die $!;
		my @info=<IN>;
		next if (@info==1);
		my $cmd="Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/network.r -P $file -V $indir/$pair.attributes.txt -T DESeq -O $indir/$pair";
		system($cmd);
	}
}





#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	20191008
Author:		zhangxq\@personalbio.cn
 Description:	
       Usage:
		Options:
		-i <input>	input file,
		-o <output>	output file,
		-h		help

USAGE
	print $usage;
	exit;
}
