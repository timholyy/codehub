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
my ($fIn,$dOut);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$fIn,
				"o:s"=>\$dOut,
				) or &USAGE;
&USAGE unless ($fIn and $dOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my %hash;
open IN,$fIn;
my $head=<IN>;
chomp $head;
my @headers=split "\t",$head;
while (<IN>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	for my $i (1..$#lines) {
		if ($lines[$i]>1000) {
			$hash{">1000"}{$headers[$i]}++
		}elsif ($lines[$i]>100) {
			$hash{"100~1000"}{$headers[$i]}++
		}elsif ($lines[$i]>10) {
			$hash{"10~100"}{$headers[$i]}++
		}elsif ($lines[$i]>1) {
			$hash{"1~10"}{$headers[$i]}++
		}elsif ($lines[$i]>0.1) {
			$hash{"0.1~1"}{$headers[$i]}++
		}elsif ($lines[$i]>0.01) {
			$hash{"0.01~0.1"}{$headers[$i]}++
		}else {
			$hash{"0~0.01"}{$headers[$i]}++
		}
	}
}

open OUT,">$dOut/expression.rangecount.txt";
print OUT join("\t","Type",@headers[1..$#headers]),"\n";
foreach my $range ("0~0.01","0.01~0.1","0.1~1","1~10","10~100","100~1000",">1000") {
	print OUT join("\t",$range,map{$hash{$range}{$_}||0 }@headers[1..$#headers]),"\n";
}
close OUT;

`Rscript $Bin/distribution_barplot.r $dOut/expression.rangecount.txt $dOut `;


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
		-i <file>	expression file,fpkm or tpm/cpm

		-o <file>	outfile

		-h		help

USAGE
	print $usage;
	exit;
}
