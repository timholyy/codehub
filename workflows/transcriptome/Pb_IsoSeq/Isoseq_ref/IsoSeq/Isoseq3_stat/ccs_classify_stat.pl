#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use JSON;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($lima_dir,$dOut,$refine_dir);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"refine:s"=>\$refine_dir,
				"lima:s"=>\$lima_dir,
				) or &USAGE;
&USAGE unless ($lima_dir and $dOut and $refine_dir );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my %summary;

my @lima_summary=`find $lima_dir -name '*lima.summary' ` ;

foreach my $file (@lima_summary) {
	chomp $file;
	open LIMA,$file or die $!;
	while (<LIMA>) {
		chomp $_;
		$summary{"total_ccs"}+=$1 if($_=~/ZMWs input\s+\(A\)\s:\s(\d+)/);
	}
	close LIMA;
}

my @refine_summary=`find $refine_dir -name '*summary.json' ` ;

foreach my $file (@refine_summary) {
	chomp $file;
	open IN,$file or die $!;
	my $context;
	read(IN,$context,-s $file);
	my $json_code=decode_json($context);
	$summary{"FL_reads"}+=$json_code->{"num_reads_fl"};
	$summary{"FL_non-chimera_reads"}+=$json_code->{"num_reads_flnc"};
	$summary{"FLnc_withPolyA_reads"}+=$json_code->{"num_reads_flnc_polya"};
	close IN;
}
$summary{"nFL_reads"}=$summary{"total_ccs"}-$summary{"FL_reads"};
$summary{"FL_chimera_reads"}=$summary{"FL_reads"}-$summary{"FL_non-chimera_reads"};
$summary{"FLnc_withoutPolyA_reads"}=$summary{"FL_non-chimera_reads"}-$summary{"FLnc_withPolyA_reads"};


mkdir $dOut unless (-d $dOut);
open OUT,">$dOut/classify_summary.txt";
print OUT "classification\tNumber\n";
print OUT join("\n",map{$_."\t".$summary{"$_"}}("total_ccs","nFL_reads","FL_chimera_reads","FL_non-chimera_reads","FLnc_withoutPolyA_reads","FLnc_withPolyA_reads")),"\n";


my $R_stat="Rscript $Bin/classify_stat.r $dOut/classify_summary.txt $dOut/";
`$R_stat`;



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

sub max{#&max(lists or arry);
	my $max=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$max=$max>$temp?$max:$temp;
	}
	return $max;
}

################################################################################################################

sub min{#&min(lists or arry);
	my $min=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$min=$min<$temp?$min:$temp;
	}
	return $min;
}

################################################################################################################

sub revcom(){#&revcom($ref_seq);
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
      Modify:	
 Description:	This program is used to ......
       Usage:
		Options:
		-refine <dir>  isoseq3 refine out directory,forced

		-lima <dir>	lima out directory,forced

		-o <dir>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
