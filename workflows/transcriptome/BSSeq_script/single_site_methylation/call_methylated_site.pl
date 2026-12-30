#!/usr/bin/perl -w
use strict;
use warnings;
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
my ($cx,$dOut,$convertion,$sample);

GetOptions(
				"help|?" =>\&USAGE,
				"cx:s"=>\$cx,
				"r:s"=>\$convertion,
				"s:s"=>\$sample,
				"o:s"=>\$dOut,
				) or &USAGE;
&USAGE unless ($cx and $dOut and $convertion);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless(-d $dOut);
unless ($sample) {
	($sample)=$cx=~/([^\/]+)_clean/;
}
my $read_buffer;
open IN,$cx or die $!;
open RCMD,">$dOut/$sample.callMC.tmp";
`rm  $dOut/$sample.p` if -f "$dOut/$sample.p";
while (<IN>) {
	print RCMD $_;
	if ($. % 1000000 ==0) {
		print "process : $. lines\n";
		close RCMD;
		`Rscript $Bin/mc_binmol.r  $dOut/$sample.callMC.tmp $dOut/$sample.p $convertion`;
		open RCMD,">$dOut/$sample.callMC.tmp";

	}
}close RCMD;
`Rscript $Bin/mc_binmol.r  $dOut/$sample.callMC.tmp $dOut/$sample.p $convertion`;


open TMP,"$dOut/$sample.p";
open RES,">$dOut/$sample.CX.result.xls";
print RES join("\t","chr","position","strand","methylation_level","mC_count","umC_count","pvalue","context"),"\n";
while (<TMP>) {
	chomp $_;
	next unless($_=~/\S/);
	my @lines=split "\t",$_;
	my $ml= $lines[3]+$lines[4] > 0 ? $lines[3]/($lines[3]+$lines[4]): 0 ;
	print RES join("\t",@lines[0,1,2],$ml,@lines[3..$#lines]),"\n";

}
close RES;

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
		-i1 <file>	read 1 file,fastq format,forced

		-i2 <file>	read 2 file,fastq format,forced

		-h		help

USAGE
	print $usage;
	exit;
}
