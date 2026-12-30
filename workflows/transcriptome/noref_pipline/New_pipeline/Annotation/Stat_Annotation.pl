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

#$/=">";
my %hash;
my $total;
open (UPSET,">$dOut/annotation.upset.xls") or die $!;
while (<IN>) {
	chomp;
	next if (/^$/);
	my @lines=split /\t/,$_;
	if($lines[3] eq "KEGG"){
		print UPSET join("\t",@lines[0,2..4,6..$#lines]),"\n";
		next;
	}
	$hash{"GO"}++ if($lines[2] ne '-');
	$hash{"KEGG"}++ if($lines[3] ne '-');
	$hash{"Pfam"}++ if($lines[4] ne '-');
	$hash{"eggNOG"}++ if($lines[5] ne '-');
	$hash{"Swissprot"}++ if($lines[7] ne '-');
	$hash{"NR"}++ if($lines[8] ne '-');
	$hash{"All"}++ if($lines[2] ne '-' && $lines[3] ne '-' && $lines[4] ne '-' && $lines[5] ne '-' && $lines[7] ne '-'&& $lines[8] ne '-');
	$total++;
	print UPSET join("\t",$lines[0],map{my $tag=1 ;$tag=0 if($_ eq "-");$tag}@lines[2..5,7..$#lines]),"\n";
}
close IN;

close UPSET;
open (OUT,">$dOut/annotation.summary.xls") or die $!;
print OUT "Database\tNumber\tPercentage\n";
print OUT "NR\t",sprintf("%d\t%.2f\n",$hash{"NR"},$hash{"NR"}*100/$total);
print OUT "GO\t",sprintf("%d\t%.2f\n",$hash{"GO"},$hash{"GO"}*100/$total);
print OUT "KEGG\t",sprintf("%d\t%.2f\n",$hash{"KEGG"},$hash{"KEGG"}*100/$total);
print OUT "Pfam\t",sprintf("%d\t%.2f\n",$hash{"Pfam"},$hash{"Pfam"}*100/$total);
print OUT "eggNOG\t",sprintf("%d\t%.2f\n",$hash{"eggNOG"},$hash{"eggNOG"}*100/$total);
print OUT "Swissprot\t",sprintf("%d\t%.2f\n",$hash{"Swissprot"},$hash{"Swissprot"}*100/$total);
print OUT "In all database\t",sprintf("%d\t%.2f\n",$hash{"All"},$hash{"All"}*100/$total);
close OUT;

`Rscript  $Bin/ann.r $dOut/annotation.summary.xls $dOut`;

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
		-i <file>	input file,xxx format,forced

		-o <file>	output directory,optional

		-h		help

USAGE
	print $usage;
	exit;
}
