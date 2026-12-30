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
my ($fIn,$fOut,$annotation,$col,$nohead);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$fIn,
				"a:s"=>\$annotation,
				"o:s"=>\$fOut,
				"c:i"=>\$col,
				"nohead!"=>\$nohead,
				) or &USAGE;
&USAGE unless ($fIn and $annotation and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

$col||=1;
$col--;


my %hash;
open AN,$annotation or die $!;
chomp (my $head=<AN>);
my @headers=split "\t",$head;
while (<AN>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	map {$hash{$lines[0]}{$headers[$_]}=$lines[$_]}(1..$#headers);
}close AN;

open IN,$fIn or die $!;
open OUT,">$fOut" ;

while (<IN>) {
	chomp $_;
	next if(/^$/);
	if($.==1 && $nohead){
                print OUT join("\t","ID",@headers[1..$#headers]),"\n";
                
 
	}
	if ($.==1 && !$nohead) {
		print OUT join("\t",$_,@headers[1..$#headers]),"\n";
		next;
	}
	my @lines=split "\t",$_;
	my @hits;
	if (!exists $hash{$lines[$col]}) {
		@hits=("-") x $#headers ;
	}else {
		@hits=map{$hash{$lines[$col]}{$_}}@headers[1..$#headers];
	}

	print OUT join("\t",$_,@hits),"\n";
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
		-i <file>	input file

		-a <file>	annotation file

		-o <file>	output file

		-c <file>	geneid colum in input file,  default is 1


		-h		help

USAGE
	print $usage;
	exit;
}
