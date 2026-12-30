#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use ScriptManager;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$fOut,$cut);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$fIn,
				"o:s"=>\$fOut,
				"c:s"=>\$cut,
				) or &USAGE;
&USAGE unless ($fIn and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$cut||=0;

open IN,$fIn or die $!;
open OUT,">$fOut";
my $head=<IN>;
print OUT $head;
while (<IN>) {
	chomp $_;
	next if(/^$/||/^#/);
	my @lines=split /\s+/,$_;
	foreach my $i (1..$#lines) {
		if ($lines[$i] > $cut) {
			$lines[$i]=1
		}else{
			$lines[$i]=0
		}
	}
	print OUT join("\t",@lines),"\n";
}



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
		-i <file>	matrix file, fpkm or read count 
		-o <file>	matrix file, can be read by upsetR
		-c <float>	number used to cutoff expression, number greater will change to 1,others 0 ,default is 0

		-h		help

USAGE
	print $usage;
	exit;
}
