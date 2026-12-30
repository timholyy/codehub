#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use Cwd;
use Cwd 'abs_path';
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($infile,$pattern,$outdir);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
#				"p:s"=>\$pattern,
				"o:s"=>\$outdir,
#				"i:s"=>\$indir,
#				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################
my %hash;
my $merge;

open (IN,"$infile") or die $!;
while (<IN>) {
	chomp;
	my ($sample,$library,@read)=split/\t/;
#	my ($lib)=basename $read[0]=~/($pattern.*?)[-_]/i;
	$merge=1 if ($hash{$sample});
	push @{$hash{$sample}},[@read,$library];
}

if ($merge) {
	$outdir=abs_path $outdir;
	mkdir $outdir unless (-d "$outdir");
}
open (OUT,">$outdir/merge.sh") or die $! if ($merge);
for my $sample (keys %hash) {
	if (@{$hash{$sample}}>1) {
		my @r1;
		my @r2;
		my $lib;
		for (my $i=0;$i<@{$hash{$sample}} ;$i++) {
			my $read=${$hash{$sample}}[$i];
			my $r1=$read->[0];
			my $r2=$read->[1];
			$lib=$read->[2];
			push @r1,$r1;
			push @r2,$r2;
		}
		if ($lib=~/lrx/i) {
			print OUT "bsub.sh $sample.merge1 \"cat ".join(" ",@r1)." > $outdir/$lib\_S1_L001_R1_001.fastq.gz\"\n";
			print OUT "bsub.sh $sample.merge2 \"cat ".join(" ",@r2)." > $outdir/$lib\_S1_L001_R2_001.fastq.gz\"\n";
		}else{
			print OUT "bsub.sh $sample.merge1 \"cat ".join(" ",@r1)." > $outdir/$sample.$lib\_R1.fq.gz\"\n";
			print OUT "bsub.sh $sample.merge2 \"cat ".join(" ",@r2)." > $outdir/$sample.$lib\_R2.fq.gz\"\n";
		}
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
Program Date:	20191008
Author:		zhangxq\@personalbio.cn
 Description:	
       Usage:
		Options:
		-i <input>	raw_fastq.txt,
		-p <input>	pattern,LRA/LRP,
		-o <output>	output dir,
		-h		help

USAGE
	print $usage;
	exit;
}
