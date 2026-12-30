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

my ($indir,$map,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$indir,
				"m:s"=>\$map,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless ($indir);
#######################################################################################
#Main
#######################################################################################
my %clean_read;
my @summary=glob "$indir/*.summary";
for my $file (@summary) {
	open (IN,"$file") or die $!;
	my @info=<IN>;
	$clean_read{(split/\t/,$info[1])[0]}=(split/\t/,$info[1])[13];
}

open IN, $map or die $!;
open OUT,">$outfile";
while(<IN>){
        chomp;
        my @c=split /\t/;
        if($c[0] eq "Sample"){
                print OUT join("\t",$c[0],"Clean_Reads",@c[1,2,3]),"\n";
                next;
        }
        if($clean_read{$c[0]}){
                my $maprate=(sprintf "%.2f",$c[1]/$clean_read{$c[0]}*100);
                print OUT join("\t",$c[0], $clean_read{$c[0]}, $c[1]." ($maprate%)", @c[2,3]),"\n";
        }else{
                 die "[ERROR]There is no clean reads number for $c[0]. Please check your $c[0].summary!\n";
        }
}
close IN;
close OUT;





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
