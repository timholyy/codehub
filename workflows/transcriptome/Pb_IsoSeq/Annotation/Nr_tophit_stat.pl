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
my ($fIn,$dOut);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"i:s"=>\$fIn,
				) or &USAGE;
&USAGE unless ($fIn and $dOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
open (IN,$fIn) or die $!;
my %SpeHash;my %error;my $uncount;
#$/=">";
my (%evalue,%identity);
open TOP,">$dOut/unigene.blast_tophit.xls";
my $old=1;
while (<IN>) {
	chomp;
	next if (/^$/);
	my @lines=split /\t/,$_;
	next if($lines[0] eq $old);
	print TOP $_,"\n";
	next if(/query_name/);
#	my $identity=$lines[3]/$lines[4];
	my $identity=$lines[10]/100;
	$identity{"<40%"}++ if($identity < 0.4);
	$identity{'40%~60%'}++ if($identity <0.6 && $identity >= 0.4);
	$identity{'60%~80%'}++ if($identity <0.8 && $identity >= 0.6);
	$identity{'80%~95%'}++ if($identity <0.95 && $identity >= 0.8);
	$identity{'95%~100%'}++ if( $identity >= 0.95);
	$evalue{0}++ if($lines[9] == 0);
	$evalue{'0~1e-100'}++ if($lines[9] <= 1e-100 && $lines[9] > 0);
	$evalue{'1e-100~1e-60'}++ if($lines[9] <= 1e-60 && $lines[9] > 1e-100);
	$evalue{'1e-60~1e-45'}++ if($lines[9] <= 1e-45 && $lines[9] > 1e-60);
	$evalue{'1e-45~1e-30'}++ if($lines[9] <= 1e-30 && $lines[9] > 1e-45);
	$evalue{'1e-15~1e-30'}++ if($lines[9] <= 1e-15 && $lines[9] > 1e-30);
	$evalue{'1e-5~1e-15'}++ if($lines[9] <= 1e-5 && $lines[9] > 1e-15);
	my ($species) = $_ =~ / \[([\w\.\(\)\\\-\[\]]+ +[^\]|\[]+)\]/;
	$species=~s/\#//g;
	if($species){
		if(defined){
			$SpeHash{$species}++
		}else{
			$SpeHash{$species}=1
		}
	}else{
		$uncount ++;
		$error{$_}=1;
	}
	$old=$lines[0];
}

open SP,">$dOut/unigene.tophit.species.xls";
print SP "Species\tHit number\n";
foreach my $spe (sort{ $SpeHash{$b} <=> $SpeHash{$a}} keys %SpeHash){
	print SP $spe,"\t",$SpeHash{$spe},"\n";
}
#print SP "NA\t$uncount\n";



open (OUT,">$dOut/unigene.tophit.evalue_identity.xls") or die $!;
print OUT "Distribution of the E value\n";
map {print OUT $_,"\t",$evalue{$_},"\n"}keys %evalue;
print OUT "Distribution of the identity\n";
map {print OUT $_,"\t",$identity{$_},"\n"}keys %identity;

close IN;
close OUT;


`Rscript $Bin/NR_evalue_and_identity.r $dOut/unigene.tophit.evalue_identity.xls $dOut/`;
`Rscript $Bin/NR_species.r $dOut/unigene.tophit.species.xls $dOut/`;

#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################
# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	2016.08.18
 Description:	
       Usage:
		Options:
		-i <file>	input file,xxx format,forced

		-o <dir>	output directory,optional

		-h		help

USAGE
	print $usage;
	exit;
}
