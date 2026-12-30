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
my ($dIn,$fOut,$batch);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$dIn,
				"o:s"=>\$fOut,
				"batch"=>\$batch,
				) or &USAGE;
&USAGE unless ($dIn and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
my @files=`find $dIn -name "*PE_report.txt"`;

open OUT,">$fOut";
print OUT join("\t","Sample","BS conversion rate","BS conversion rate %\n");
my %hash;
foreach my $file (sort @files) {
	chomp $file;
	my($sample)=$file=~/([^\/]+)_clean/;
	if ($batch) {
		$sample=~s/\d+\.//;
	}

	open IN,$file or die $!;
	my $content;
	read(IN,$content,-s $file);
	my ($total_C)=$content=~/Total number of C's analysed:\s+(\d+)/m;
	$hash{$sample}{"total_C"}+=$total_C;
	my ($umCpG)=$content=~/Total unmethylated C's in CpG context:\s+(\d+)/m;
	my ($umCHG)=$content=~/Total unmethylated C's in CHG context:\s+(\d+)/m;
	my ($umCHH)=$content=~/Total unmethylated C's in CHH context:\s+(\d+)/m;
	$hash{$sample}{"umCpG"}+=$umCpG;
	$hash{$sample}{"umCHG"}+=$umCHG;
	$hash{$sample}{"umCHH"}+=$umCHH;

#	print OUT join("\t",$sample,($umCpG+$umCHH+$umCHG)/$total_C,sprintf("%.2f",($umCpG+$umCHH+$umCHG)*100/$total_C)),"\n";
}

foreach my $sample (sort keys %hash) {
	my $total_C=$hash{$sample}{"total_C"};
	my $umCpG=$hash{$sample}{"umCpG"};
	my $umCHG=$hash{$sample}{"umCHG"};
	my $umCHH=$hash{$sample}{"umCHH"};
	print OUT join("\t",$sample,($umCpG+$umCHH+$umCHG)/$total_C,sprintf("%.2f",($umCpG+$umCHH+$umCHG)*100/$total_C)),"\n";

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
		-i <dir>	

		-o <file>	

		-h		help

USAGE
	print $usage;
	exit;
}
