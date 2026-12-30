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

my ($gtf,$anno,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"g:s"=>\$gtf,
				"a:s"=>\$anno,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless ($gtf);
#######################################################################################
#Main
#######################################################################################
my %name;
my %note;



open (IN,"$gtf") or die $!;
while (<IN>) {
	chomp;
	my @list=split/\t/;
	if ($list[2] && $list[8]=~/gene_id\s+\"(.*?)\".*gene\s+\"(.*?)\"/) {
		my $gene_id=$1;
		my $gene_name=$2;
		$name{$gene_id}=$gene_name;
		if ($list[8]=~/note\s+\"(.*?)\"/) {
			$note{$gene_id}=$1;
		}
	}
}

open (IN,"$anno") or die $!;
open (OUT,">$outfile") or die $!;

while (<IN>) {
	chomp;
	my @list=split/\t/;
	if ($name{$list[0]}) {
		$list[6]=$name{$list[0]};
	}
#	if ($note{$list[0]}) {
#		$list[11]=$note{$list[0]};
#	}
	print OUT join("\t",@list)."\n";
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
		-g <input>	input gtf file,
		-a <input>	input anno file,
		-o <output>	output file,
		-h		help

USAGE
	print $usage;
	exit;
}
