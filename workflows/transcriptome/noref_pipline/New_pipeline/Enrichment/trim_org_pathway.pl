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
my ($dIn,$dOut);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"i:s"=>\$dIn,
				) or &USAGE;
&USAGE unless ($dIn  and $dOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless(-d $dOut);

my @files=glob($dIn."/*");
open TMP,">$dOut/trim_log";
foreach my $file (@files) {

	my $name=basename($file);
	print $name,"\n";
	open IN,$file;
	my $context='';
	read(IN,$context,-s $file);
	my $text='';
	($context,$text)=check_sufix($context);
	open OUT,">$dOut/$name";
	print OUT $context;
	close IN;close OUT;
	print TMP $name,"\t",$text,"\n";
}



sub check_sufix{
	my $context=$_[0];
	my $subfix='';
	while (1) {
		my @lastword=$context=~/(.)$/mg;
		my %chr=map{$_=>1}@lastword;
		if (scalar(keys %chr)>1) {
			last;
		}
		$context=~s/.$//mg;
		$subfix=$lastword[0].$subfix;
	}
	return ($context,$subfix);


	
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
	#........................ATTCCC->GGGAAT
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
		-i <file>	input file,forced

		-o <file>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
