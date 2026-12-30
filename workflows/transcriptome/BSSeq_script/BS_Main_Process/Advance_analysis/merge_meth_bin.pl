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
				"o:s"=>\$fOut,
				"i:s"=>\$fIn,
				) or &USAGE;
&USAGE unless ($fIn  and $fOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
# my %hash;
# open FPKM,"/Business/psn_company/t10/work/YFnj20201270/TPA202111397/Q1/fpkm2" or die $!;
# my $head=<FPKM>;
# chomp $head;
# my @heads=split "\t",$head;

# while (<FPKM>) {
# 	chomp $_;
# 	my @lines=split "\t",$_;
# 	for (my $i=1;$i<@lines ;$i++) {
# 		if ($lines[$i]<10) {
# 			$hash{$heads[$i]}{$lines[0]}="low";
# 		}elsif ($lines[$i]<100) {
# 			$hash{$heads[$i]}{$lines[0]}="middle";
# 		}else{
# 			$hash{$heads[$i]}{$lines[0]}="high";
# 		}
		
# 	}
# }


my @ins=glob($fIn."/*bin.txt");
my @samples;
my %meth;

foreach my $file (@ins) {
	my ($name)=$file=~/(\w+)/;
	my ($type)=$file=~/(\w+)_bin/;
	open IN,$file;
	<IN>;
	while (<IN>) {
		chomp $_;
		next if($_!~/\S/);
		my @lines=split "\t",$_;
		#next unless(defined $hash{$name}{$lines[0]});
		foreach my $j(0..2){
		for (my $i=$j*40+1;$i< $j*40+41 ;$i+=2) {
			my $mC_type=($j==0 ? "CG":$j==1 ? "CHG":"CHH");#print $mC_type,"\n";
			my $bin=($i+1)/2;
			# $meth{$name}{$type}{$bin}{$hash{$name}{$lines[0]}}{"m"}+=$lines[$i];
			# $meth{$name}{$type}{$bin}{$hash{$name}{$lines[0]}}{"nm"}+=$lines[$i+1];
			$meth{$name}{$type}{$bin}{$mC_type}{"m"}+=$lines[$i];
#			print join("\t",$i,$name,$type,$bin,$mC_type,$lines[$i],$meth{$name}{$type}{$bin}{$mC_type}{"m"}),"\n";
			$meth{$name}{$type}{$bin}{$mC_type}{"nm"}+=$lines[$i+1];
#			print join("\t",$i,$name,$type,$bin,$mC_type,$lines[$i],$meth{$name}{$type}{$bin}{$mC_type}{"nm"}),"\n";
			#print join("\t",$i,$name,$type,$bin,$mC_type,$lines[$i+1]),"\n";
		}
		}
	
	}
	close IN;
}

open OUT,">$fOut";
print OUT join("\t","sample","position","mC_type","bin","win","methylation"),"\n";
foreach my $name (keys %meth) {
	my $bin=1; my $bin_2=0;
	foreach my $type ("upstream","UTR3","CDS","UTR5","downstream") {
		foreach my $mC_type ("CG","CHG","CHH"){
		foreach my $win (1..20) {
			#map {
			my $win_2=$bin_2*20+$win;
				my $m=$meth{$name}{$type}{$bin}{$mC_type}{"m"}||0;
			#	print join("\t", $name ,$type ,$bin,$mC_type,$m),"\n";
				my $nm=$meth{$name}{$type}{$bin}{$mC_type}{"nm"}||0;
				if($m+$nm ==0){
					print join("\t",$name,$type,$bin,$mC_type),"\n";
				}
				my $rate= $m+$nm >0 ? $m/($m+$nm) : 0;
				print OUT join("\t",$name,$type,$mC_type,$win_2,$bin,$rate),"\n";
			#}("CG","CHG","CHH");
			$bin++;
			
		}
		}
		$bin_2++;
	$bin=1;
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
