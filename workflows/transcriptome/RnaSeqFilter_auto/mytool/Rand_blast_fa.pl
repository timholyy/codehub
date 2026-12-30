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
my ($fq,$fOut,$sam);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$fOut,
				"fq:s"=>\$fq,

				) or &USAGE;
&USAGE unless ($fq and $fOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
open (OUT,">$fOut") or die $!;


my $num=0;
my %hash;
#	my $name=basename($file);
#	next if($name !~ /R1.*filter/);

if ($fq=~/\.gz/) {
	open (IN,"gunzip -dc $fq|") or die $!;
}else{
	open (IN,$fq) or die $!;
}

while (<IN>) {
	chomp;
	$_=~s/^\@//;
	my @array=split /\s/,$_;
	my $line=<IN>;
	<IN>;
	<IN>;
	chomp $line;
	$hash{$num}=$line;
	$num++;
	
}
close IN;


my %exist;



for (my $i=0;$i<50000 ;$i++) {
	my $rand=int(rand($num));
	if(exists $exist{$rand}){
		$i--;
		next;
	}
	$exist{$rand}=1;
	print OUT ">$rand\n",$hash{$rand},"\n";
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

sub binary{

	my $a=$_[0];
	my @binary;
	my $b=int($a/2);
	$binary[0]=$a%2;
	while (1) {
		if ($b==1) {
			push @binary,$b;
			last;
		}
		push @binary,$b%2;
		$b=int($b/2);

	}
	@binary=reverse @binary;
	my $bin=join '',@binary;
	return $bin;
}
#####################################################################################################################

sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
	 Contact:	Geng yongfei
Program Date:	2013.05.02	
 Description:	
       Usage:
		Options:


		-fq <Clean_fastq>	input clean fastq file

		-o <file>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
