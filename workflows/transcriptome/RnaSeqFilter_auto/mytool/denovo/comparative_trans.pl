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


# GetOptions

my (@indir,$item,$species,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s{,}"=>\@indir,
				"item:s"=>\$item,
				"s:s"=>\$species,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless (@indir);
#######################################################################################
#Main
#######################################################################################
my @fqs;
chomp(my $work_dir=`pwd`);

map {my @fq=glob "$_/*fq.gz";push @fqs,@fq} @indir;


for (my $i=0;$i<@fqs;$i+=2) {
	chdir("$work_dir");
	my $filename=basename $fqs[$i];
	my $dirname=dirname $fqs[$i];
	my ($sample)=$filename=~/(.*?)_clean/;
	my $re_sample="H".$sample;
	my $r1_path=abs_path $fqs[$i];
	my $r2_path=abs_path $fqs[$i+1];
	
	if (-d "$dirname/../../$sample") {
		open (OUT,">$dirname/../../$sample/config.txt") or die $!;
		print OUT "iterm_ID,$item\_$re_sample\n"
				."#Annotation information\n"
				."species,$species\n\n"
				."#sample information\n"
				."fastq,$re_sample,$r1_path,$r2_path\n\n"
				."group,$re_sample,$re_sample\n\n"
				."#Analysis pipline\nAnnotation,nr,yes\nAnnotation,b2g,yes\nAnnotation,KEGG,yes\nAnnotation,eggNOG,yes\nAnnotation,swissprot,yes\nAnnotation,Pfam,yes\nAnnotation,merge_stat,yes\n\n"
				."Expression,rsem,yes\nExpression,fpkm,yes\nExpression,DESeq,yes\nExpression,enrichment,yes\nExpression,heatmap,yes\n\n"
				."Structure,ORF,yes\nStructure,SSR,yes\nStructure,SNP,yes\n\n"
				."MapQC,PCA,yes\nMapQC,coverage,yes\nMapQC,density,yes\nMapQC,saturation,yes\nMapQC,correlation,yes\n\n"
				."Additional,TF,yes\nAdditional,Network,no";

		if (-d "$dirname/../../$sample/trinity_out_dir") {
			chdir("$dirname/../../$sample");
			`rm *.e *.o`;
#			`bsub.sh $item.$re_sample \"sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/denovo/noref_pre.sh\"`;
			`bsub.sh $item.$re_sample \"perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/New_pipeline/New_pipeline/RNASeq_Denovo_Main_v4.pl -cfg config.txt\"`;
		}else{
			die print $sample,"\n";
		}
	}else{
		die print $sample,"\n";
	}
}





#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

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
		-i <input>	input filter dirs,
		-item
		-s <species>
		-h		help

USAGE
	print $usage;
	exit;
}
