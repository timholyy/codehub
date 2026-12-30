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
my (@indirs,$fastqc,$outdir);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s{,}"=>\@indirs,
				"q"=>\$fastqc,
				"o:s"=>\$outdir,
#				"i:s"=>\$indir,
#				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless (@indirs);
#######################################################################################
#Main
#######################################################################################
mkdir $outdir unless (-d $outdir);
my $tmpdir="$outdir/tmp";
mkdir $tmpdir unless (-d $tmpdir);
mkdir "$tmpdir/Result" unless (-d "$tmpdir/Result");

my @fqs;
my @zips;
my $zipdir;


if ($fastqc) {
	open (my $shell,">$tmpdir/quick_qsub.sh") or die $1;

	for my $indir (@indirs) {
		my @fq=glob "$indir/*.f*q.gz";
		push @fqs,@fq;
	}

	for my $fq (@fqs) {
		$fq=~s/\.md5//g;
		my $bjob="fastqc $fq -o $tmpdir -q";
		print $shell "$bjob\n";
	}

	`perl $Bin/Quick_Qsub.pl -i $tmpdir/quick_qsub.sh -o $tmpdir -q psn`;
	@zips=glob "$tmpdir/*fastqc.zip";
}else{
	for my $indir (@indirs) {
		my @zip=glob "$indir/*fastqc.zip";
		push @zips,@zip;
	}

}



for my $zipfile (@zips) {
	my $dirname=dirname $zipfile;
	my $basename=basename $zipfile;
	my ($sample,$read)=$basename=~/(.*?)_(R[12])_.*fastqc/;
	if (!$sample) {
		print "$zipfile\n";die;
	}
	mkdir "$tmpdir/Result/$sample\_$read\_fastqc" unless (-d "$tmpdir/Result/$sample\_$read\_fastqc");
	
	$basename=~s/fastqc\.zip/fastqc/;
	`unzip -o $zipfile -d $tmpdir`;
	`cp $tmpdir\/$basename/Images/per_base_quality.png $tmpdir\/$basename/Images/per_base_sequence_content.png $tmpdir\/$basename//Images/per_sequence_quality.png $tmpdir/Result/$sample\_$read\_fastqc`;
#	`rm -r $tmpdir\/$basename`;
}

#`mv $tmpdir/Result $outdir`;
#`rm -r $tmpdir`;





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
	return sprintf("%02d_%02d_%02d", $hour, $min, $sec);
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
		-i <input>	input dirs,
		-q <input>	exe fastqc,
		-o <output>	output dir,
		-h		help

USAGE
	print $usage;
	exit;
}
