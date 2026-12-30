#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use POSIX;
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
my ($bed,$exon,$promoter,$cx_file,$fOut,$bin);

GetOptions(
				"help|?" =>\&USAGE,
				"bed:s"=>\$bed,
				"CX:s"=>\$cx_file,
				"o:s"=>\$fOut,
				"b:s"=>\$bin,
				) or &USAGE;
&USAGE unless ($bed and $cx_file  );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my %stat;
#my $bin||=20;

open CX,"bedtools intersect -a $cx_file -b $bed -wb -loj |" or die $!;
while (<CX>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	next if($lines[11] eq '.');
#	next unless $lines[5] eq $lines[14];
#	next if($lines[4]+$lines[5] < 5);
	my $bin_w=($lines[10]-$lines[9])/$bin;
	my $site_bin=ceil(($lines[1]-$lines[9]+1)/$bin_w);
	$site_bin=$bin-$site_bin+1 if ($lines[13] eq "-") ;
	$stat{$lines[11]}{$site_bin}{$lines[6]}{"m"}+=$lines[4] ;
	$stat{$lines[11]}{$site_bin}{$lines[6]}{"nm"}+=$lines[5];
}
map($_,$_)(1..$bin)
open OUT,">$fOut" ;
print OUT join("\t","ID",(map{"CG_$_","CG_$_"}(1..$bin),map{"CHG_$_","CHG_$_"}(1..$bin),map{"CHH_$_","CHH_$_"}(1..$bin))),"\n";
foreach my $gene (keys %stat) {
	print OUT join("\t",$gene,map{
		my $methy_cover=$stat{$gene}{$_}{"CG"}{"m"}||0;
		my $no_methy_cover=$stat{$gene}{$_}{"CG"}{"nm"}||0;
		my $rate="NA";
		($methy_cover,$no_methy_cover);
	}(1..$bin));
	print OUT join("\t",$gene,map{
		my $methy_cover=$stat{$gene}{$_}{"CHG"}{"m"}||0;
		my $no_methy_cover=$stat{$gene}{$_}{"CHG"}{"nm"}||0;
		my $rate="NA";
		($methy_cover,$no_methy_cover);
	}(1..$bin));
	print OUT join("\t",$gene,map{
		my $methy_cover=$stat{$gene}{$_}{"CHH"}{"m"}||0;
		my $no_methy_cover=$stat{$gene}{$_}{"CHH"}{"nm"}||0;
		my $rate="NA";
		($methy_cover,$no_methy_cover);
	}(1..$bin)),"\n";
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
Program Date:	$bin12.07.02
 Description:	
       Usage:
		Options:
		-bed <file>	read 1 file,fastq format,forced

		-CX

		-h		help

USAGE
	print $usage;
	exit;
}
