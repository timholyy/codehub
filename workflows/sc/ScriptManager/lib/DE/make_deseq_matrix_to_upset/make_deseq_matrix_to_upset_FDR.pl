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
print "\n\n[perl] $0\n";
my ($fIn,$fOut,$pvalue,$fc);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$fIn,
				"o:s"=>\$fOut,
				"p:s"=>\$pvalue,
				"f:s"=>\$fc,
				) or &USAGE;
&USAGE unless ($fIn and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$pvalue||=0.05;
$fc||=1;

my %hash;
my %groups;
open IN,$fIn or die $!;
while (<IN>) {
	chomp $_;
	my ($group,$file)=split "\t",$_;
	$groups{$group}=1;
	open DE,$file or die $!;
	while (<DE>) {
		chomp $_;
		next if($_=~/^$/||$.==1);
		my @lines=split "\t",$_;
		next if($lines[6] eq "NA");
		next if($lines[5] eq "NA");
		next if($lines[7] > $pvalue);
		next if($lines[5]!~/Inf/ && abs($lines[5]) < $fc );
		$hash{$lines[0]}{$group}=1;
	}
	close DE;
}
close IN;

my @order=sort keys %groups;

open OUT,">$fOut";
print OUT join("\t","gene",@order),"\n";
foreach my $gene (keys %hash) {
	print OUT join("\t",$gene,map{$hash{$gene}{$_}||0}@order),"\n";
}

close OUT;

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
		-i <file>	list DESeq result,must be 2 cols ,like:
					^A_vs_B	/path/to/reads_count.A_vs_B.DESeq.DE_results
					^A_vs_C	/path/to/reads_count.A_vs_C.DESeq.DE_results
					^B_vs_C	/path/to/reads_count.B_vs_C.DESeq.DE_results
		-o <file>	matrix file, can be read by upsetR
		-p <float>	pvalue to cutoff
		-f <float>	foldchange to cutoff
	 

		-h		help

USAGE
	print $usage;
	exit;
}
