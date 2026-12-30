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
my ($indir,$pre,$done,$outdir);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$indir,
				"p"=>\$pre,
				"d"=>\$done,
				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($indir);
#######################################################################################
#Main
#######################################################################################
$indir=abs_path $indir;
my $script_lib="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib";

mkdir $indir unless (-d $indir);
$outdir||=$indir;
mkdir $outdir unless (-d $outdir);

if ($pre) {
	mkdir "$indir/DNA" unless (-d "$indir/DNA");
	mkdir "$indir/RP" unless (-d "$indir/RP");
	mkdir "$indir/GTF" unless (-d "$indir/GTF");
	mkdir "$indir/Annotation" unless (-d "$indir/Annotation");
	mkdir "$indir/annoDB" unless (-d "$indir/annoDB");
}elsif ($done) {
	my @rp=glob "$indir/RP/*";
	my @rp_dir=grep {-d $_} @rp;

	open (my $ini,">$outdir/config.txt") or die $!;
	print $ini "Data=\n\n";
	print $ini "Ctrl=\n";
	print $ini "Case=\n";
	print $ini "VENN=None\n\n";
	print $ini "ProgramDirectory=\n";
	print $ini "Project_ID=\n";
	print $ini "stranded=yes\n\n";

	print $ini "gi=$indir/DNA/gi\n";
	print $ini "protein_list=$indir/GTF/protein_list\n";
	print $ini "Annotation=$indir/Annotation/Annotation.xls\n";
	print $ini "Genome=$indir/DNA/genome.fa\n";
	print $ini "Index2=$indir/DNA/genome.fa\n";
	print $ini "GTFBed=$indir/GTF/GTF.bed\n";
	print $ini "GTF=$indir/GTF/GTF\n";
	print $ini "gene_name=$indir/GTF/gene_info\n";
	print $ini "RockhopperDir=".join(",",@rp_dir)."\n";
	print $ini "annoDB=$indir/annoDB/\n";
	print $ini "cytoBand=$indir/GTF/cytoband.txt\n";
	print $ini "Chromosome=$indir/DNA/chr_list\n";
	print $ini "GTF2=$indir/GTF/GTF2\n\n";
}else{
	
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
		-i <input>	input dir, eq genome,
		-p		create  dir,
		-d		create refCfg.ini,
		-h		help

USAGE
	print $usage;
	exit;
}
