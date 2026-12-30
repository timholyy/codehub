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
my ($fIn,$fOut);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$fIn,
				"o:s"=>\$fOut,
				) or &USAGE;
&USAGE unless ($fIn and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
my %hash;
my %total;
open IN,$fIn or die $!;
while (<IN>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	my @strings=split "_x",$lines[0];
	my $name=(split "_",$strings[0])[0];
	$hash{$name}{$lines[5]}{$lines[10]}{"uniq"}++;
	$hash{$name}{$lines[5]}{$lines[10]}{"total"}+=$strings[1];
	$total{$name}{$lines[5]}+=$strings[1];
}
open OUT,">$fOut";
print OUT join("\t","ID","chr","strand","uniq","total"),"\n";
foreach my $sample (keys %hash) {
	foreach my $chr (sort {$total{$sample}{$b}<=>$total{$sample}{$a}}keys %{$total{$sample}}) {
		$hash{$sample}{$chr}{"-"}{"uniq"}||=0;
		$hash{$sample}{$chr}{"-"}{"total"}||=0;
		$hash{$sample}{$chr}{"+"}{"uniq"}||=0;
		$hash{$sample}{$chr}{"+"}{"total"}||=0;
		print OUT join("\t",$sample,$chr,"-",0-$hash{$sample}{$chr}{"-"}{"uniq"},0-$hash{$sample}{$chr}{"-"}{"total"}),"\n";
		print OUT join("\t",$sample,$chr,"+",$hash{$sample}{$chr}{"+"}{"uniq"},$hash{$sample}{$chr}{"+"}{"total"}),"\n";
	}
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
		-i <file>	map result file,arf format,forced

		-o <file>	output file,forced

		-h		help

USAGE
	print $usage;
	exit;
}
