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
my ($intron,$exon,$promoter,$cx_file,$fOut);

GetOptions(
				"help|?" =>\&USAGE,
				"region:s"=>\$intron,
				"CX:s"=>\$cx_file,
				"o:s"=>\$fOut,
				) or &USAGE;
&USAGE unless ($intron and $cx_file  );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my %stat;

open CX,"bedtools intersect -a $cx_file -b $intron -wb -loj |" or die $!;
my $old="begin";
my $statue="no";
while (<CX>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	next if($lines[8] eq '.');
#	next unless $lines[5] eq $lines[14];
	if($old ne $lines[1]){
		$statue="no" ;
		$old=$lines[1];
	}
	next if($old eq $lines[1] && $statue eq "pase");
	$stat{$lines[6]}{"m"}+=$lines[4] ;
	$stat{$lines[6]}{"nm"}+=$lines[5];
	$statue="pase";
}
open OUT,">$fOut" ;
foreach my $context (keys %stat) {
	my $methy_cover=$stat{$context}{"m"}||0;
	my $no_methy_cover=$stat{$context}{"nm"}||0;
	print OUT join("\t",$context,$methy_cover,$no_methy_cover,sprintf("%.2f",100*$methy_cover/($methy_cover+$no_methy_cover))),"\n" if($no_methy_cover+$methy_cover > 0);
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
		-region <file>	read 1 file,fastq format,forced

		-CX

		-h		help

USAGE
	print $usage;
	exit;
}
