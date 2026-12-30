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

my (@indir,$item,$species,$denovo,$compare,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s{,}"=>\@indir,
				"item:s"=>\$item,
				"s:s"=>\$species,
				"d"=>\$denovo,
				"c"=>\$compare,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless (@indir);
#######################################################################################
#Main
#######################################################################################
my @fqs;
my %dir_sample;

chomp(my $work_dir=`pwd`);
mkdir "$work_dir/commamd" unless (-d "$work_dir/commamd");
open (CMD,">$work_dir/commamd/pip.cmd") or die $!;

map {
	my %delete;
	my @fq=glob "$_/*fq.gz*";push @fqs,@fq;
	my $dir=$_;
	map {
		my $filename=basename $_;
		my ($sample)=$filename=~/(.*?)_clean/;
		if (!$delete{$sample}) {
			push @{$dir_sample{$dir}},$sample;
		}
	} @fq;
} @indir;

if ($denovo) {

	for (my $i=0;$i<@fqs;$i+=2) {
		chdir("$work_dir");
		my $filename=basename $fqs[$i];
		my $dirname=dirname $fqs[$i];
		my ($sample)=$filename=~/(.*?)_clean/;
		my $r1_path=abs_path $fqs[$i];
		my $r2_path=abs_path $fqs[$i+1];
		
		if (-d "$dirname/../../$sample") {
			my $each_sample_path=abs_path "$dirname/../../$sample";
			my $report_tmp_path=abs_path "$dirname/../../report_tmp";

			open (OUT,">$each_sample_path/config.txt") or die $! unless (-s "$each_sample_path/config.txt");
			print OUT "iterm_ID,$item\_$sample\n"
					."#Annotation information\n"
					."species,$species\n\n"
					."#sample information\n"
					."fastq,$sample,$r1_path,$r2_path\n\n"
					."group,$sample,$sample\n\n"
					."#Analysis pipline\nAnnotation,nr,yes\nAnnotation,b2g,yes\nAnnotation,KEGG,yes\nAnnotation,eggNOG,yes\nAnnotation,swissprot,yes\nAnnotation,Pfam,yes\nAnnotation,merge_stat,yes\n\n"
					."Expression,rsem,yes\nExpression,fpkm,yes\nExpression,DESeq,yes\nExpression,enrichment,yes\nExpression,heatmap,yes\n\n"
					."Structure,ORF,yes\nStructure,SSR,yes\nStructure,SNP,yes\n\n"
					."MapQC,PCA,yes\nMapQC,coverage,yes\nMapQC,density,yes\nMapQC,saturation,yes\nMapQC,correlation,yes\n\n"
					."Additional,TF,yes\nAdditional,Network,no" unless (-s "$each_sample_path/config.txt");

			open (OUT,">$each_sample_path/RNASeq_noref_variable_cfg.ini") or die $! unless (-s "$each_sample_path/RNASeq_noref_variable_cfg.ini");
			print OUT "[array]\n"
						."de_pairs=\n"
						."RNASeq_samples=$sample\n\n"
						."[variable]\n"
						."tmpdir=Tables\n"
						."Density_dir=06_MapQC/Density\n"
						."GeneBodyCoverage_dir=06_MapQC/Coverage\n"
						."FastQC_dir=../fastqc/Result/\n"
						."TF_dir=09_TFs\n"
						."Heatmap_dir=08_Heatmap\n"
						."Expression_dir=03_Expression\n"
						."Density_dir=06_MapQC/Density\n"
						."ORF_dir=07_Structure/ORF\n"
						."PCA_dir=06_MapQC/PCA\n"
						."Annotation_dir=02_Annotation\n"
						."Correlation_dir=06_MapQC/Correlation\n"
						."FilterSummary_dir=../Filter/Clean_cutData\n"
						."SNP_dir=07_Structure/SNP\n"
						."Assembly_dir=01_Assembly\n"
						."Saturation_dir=06_MapQC/Saturation\n"
						."SSR_dir=07_Structure/SSR\n" unless (-s "$each_sample_path/RNASeq_noref_variable_cfg.ini");

			mkdir "$each_sample_path/report_tmp" unless (-d "$each_sample_path/report_tmp");
#			`cp $report_tmp_path/project_info.txt $each_sample_path/report_tmp`;
#			`head -1 $report_tmp_path/library_info.txt >$each_sample_path/report_tmp/library_info.txt`;
#			`grep $sample $report_tmp_path/library_info.txt >> $each_sample_path/report_tmp/library_info.txt`;

			if (-d "$each_sample_path/trinity_out_dir") {

				chdir("$each_sample_path");
#				`rm *.e *.o`;
				print CMD "cd $each_sample_path"
							." && sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/denovo/noref_pre.sh"
							." && perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/New_pipeline/New_pipeline/RNASeq_Denovo_Main_v4.pl -cfg $each_sample_path/config.txt\n\n";
#				`bsub.sh report \"sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/denovo/noref_report.sh1\"`;
#				`cp 07_Structure/ORF/Unigene.fa.transdecoder.cds /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/project/Tnj201908032/TPL201910009/ProteinAjust/$sample.cds.fasta`;
				`cp 02_Annotation/Annotation.result.xls /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/project/Tnj201908032/TPL201910009/ProteinAjust/$sample.Annotation.result.xls`;

			}else{
				die "Not find trinity of $sample\n";
			}
		}else{
			die "Not find: $sample\n";
		}
	}
}

chdir("$work_dir");

if ($compare) {
	mkdir "ProteinAjust" unless (-d "ProteinAjust");
	for my $dir (@indir) {
		map {
			if (-s "$dir/../../$_/07_Structure/ORF/Unigene.fa.transdecoder.pep") {
				`cp $dir/../../$_/07_Structure/ORF/Unigene.fa.transdecoder.pep ProteinAjust/H$_.protein.fasta`;
			}
		} @{$dir_sample{$dir}};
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
		-d <denovo>
		-c <compare>
		-h		help

USAGE
	print $usage;
	exit;
}
