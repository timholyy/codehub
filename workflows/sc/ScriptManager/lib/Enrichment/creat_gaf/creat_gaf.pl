#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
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
my ($fIn,$fOut,$obo);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$fOut,
				"annotation:s"=>\$fIn,
				"obo:s"=>\$obo,
				) or &USAGE;
&USAGE unless ($fIn and $fOut and $obo);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
my %go_categore;
open (IN,$obo) or die $!;
$/="[Term]\n";
while (<IN>) {
	chomp;
	if (/^$/ || !/^id: G/){
#		print ;
		next;
	}
	my @lines=split /\n/,$_;
	my ($GO)=$lines[0]=~/id: (GO:\d{7})/;
	my $space="-";
	if ($lines[2] =~/biological_process/) {
		$space="P";
	}elsif ($lines[2] =~/molecular_function/) {
		$space="F";
	}elsif ($lines[2]=~/cellular_component/) {
		$space="C";
	}else{
		print $_,"\n";
	}
	next if($_=~/is_obsolete: true/m);
	$go_categore{$GO}=$space;
	
	
}
close IN;

my %hash;

open (OUT,">$fOut") or die $!;
$/="\n";
open ANN,$fIn or die $!;

while (<ANN>) {
	chomp;
	next if (/^$/ );
	my ($gene)=$_=~/^(\S+)/;
	my @terms=$_=~/(GO:\d{7})/g;
	foreach my $key (@terms) {
		unless (exists $go_categore{$key}) {
#			print $gene,"\t",$key,"\n";
			next;
		}
		print OUT join("\t","Trinity",$gene,$gene,"-",$key,$gene,"-","-",$go_categore{$key},"-","-","-","-","-","-","-","-"),"\n" unless(exists $hash{join("\t","Trinity",$gene,$gene,"-",$key,$gene,"-","-",$go_categore{$key},"-","-","-","-","-","-","-","-")});
		$hash{join("\t","Trinity",$gene,$gene,"-",$key,$gene,"-","-",$go_categore{$key},"-","-","-","-","-","-","-","-")}=1;
	}
#	die;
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
		-annotation <file>	input file,xxx format,forced

		-obo

		-o <file>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
