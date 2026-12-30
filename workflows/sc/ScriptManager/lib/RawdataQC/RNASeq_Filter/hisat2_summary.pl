#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use Switch;
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($dIn,$fOut);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$fOut,
				"i:s"=>\$dIn,
				) or &USAGE;
&USAGE unless ($dIn  and $fOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my @files=glob($dIn."/*summary.txt");
my %summary;
foreach my $file (@files) {
	my ($sample)=$file=~/([^\/]+).summary.txt/;
	open IN,$file or die $!;
	while (<IN>) {
		chomp $_;
		my ($number)=$_=~/\s*(\d+)/;
		switch($.){
			case 1 {$summary{$sample}{"total"}=$number*2}
			case 4 {$summary{$sample}{"unique"}+=$number*2}
			case 5 {$summary{$sample}{"muti"}+=$number*2}
			case 8 {$summary{$sample}{"unique"}+=$number*2}
			case 13 {$summary{$sample}{"unique"}+=$number}
			case 14 {$summary{$sample}{"muti"}+=$number}
		
		
		}
	}
	close IN;
}

open OUT,">$fOut";
print OUT "sample\ttotal_reads\tmapped_reads\t%\tunique_mapped_reads\t%\tmultiple_mapped_reads\t%\n";
foreach my $sample (sort keys %summary) {
	my ($total,$uniq,$multi)=map{$summary{$sample}{$_}}("total","unique","muti");
	my $mapped=$uniq+$multi;
	print OUT join("\t",$sample,$total,$mapped,sprintf("%.2f",$mapped*100/$total),$uniq,sprintf("%.2f",$uniq*100/$mapped),$multi,sprintf("%.2f",$multi*100/$mapped)),"\n";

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
