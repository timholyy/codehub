#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$dOut,$map);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$fIn,
				"map:s"=>\$map,
				) or &USAGE;
&USAGE unless ($fIn );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$map||="n";
$dOut=dirname($fIn);
mkdir $dOut unless(-d $dOut);
open (IN,$fIn) or die $!;
my $head=<IN>;chomp $head;
open (OUT,">$dOut/all.url.txt");
#$/=">";
print OUT $head,"\tURL\n";
while (<IN>) {
	chomp;
	next if (/^$/ || /DEG_number/);
	my @lines=split /\t/,$_;
	next unless ($lines[6] > 0) ;
	print "perl $Bin/GetMapPNG.pl -ko $lines[0] -up $lines[11] -down $lines[12] -o $dOut\n";
	my $url=`perl $Bin/GetMapPNG.pl -ko $lines[0] -up $lines[11] -down $lines[12] -o $dOut -map $map;`;
	print OUT $_,"\t",$url;
}
close IN;






#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}

################################################################################################################


sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-i <file>	input file,xxx format,forced

		-o <file>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
