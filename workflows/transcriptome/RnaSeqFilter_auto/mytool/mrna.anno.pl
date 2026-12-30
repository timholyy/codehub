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
my ($indir,$blast2go,$outdir);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$indir,
				"o:s"=>\$outdir,
#				"i:s"=>\$indir,
#				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($indir);
#######################################################################################
#Main
#######################################################################################
#$outdir||=dirname $indir;
#mkdir $outdir unless (-d "$outdir");
$indir=abs_path $indir;

my $script_lib="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/";

open (OUT,">$indir/anno.sh");
my $cmd="perl $script_lib/Annotation/mergeAnnotation/mergeAnnotation.pl "
		."-o $indir "
		."-u $indir/newTranscript.fasta "
		."-n $indir/NR/table "
		."-g $indir/GO/b2g_result.annot "
		."-k $indir/KEGG/ko.txt "
		."-e $indir/eggNOG/eggNOG.result "
		."-s $indir/Swissprot/swissprot.tophit\n";


$cmd.="perl $script_lib/Enrichment/creat_gaf/creat_gaf.pl -annotation $indir/Annotation.result.xls -obo /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/noref_piplibe/Enrichment/gene_ontology_edit.obo -o $indir/GO/annotation.gaf\n";
$cmd.="perl $script_lib/Annotation/GO_level2/GO_level2.pl -gaf $indir/GO/annotation.gaf -obo /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/noref_piplibe/Enrichment/gene_ontology_edit.obo -o $indir/GO\n";
$cmd.="perl $script_lib/Tools/write_excel/write_excel.pl -i $indir/GO/GO_level2.xls -o $indir/GO/GO_level2.xlsx\n";

$cmd.="perl $script_lib/Annotation/kegg_level2/kegg_level2.pl -Annotation $indir/Annotation.result.xls -out_dir $indir/KEGG\n";
$cmd.="perl $script_lib/Structure/mergeNewTranscriptTmpAndAnnotation/mergeNewTranscriptTmpAndAnnotation.pl -tmp $indir/newTranscript.tmp -anno $indir/Annotation.result.xls -o $indir/newTranscript.Annotation.xls\n";
$cmd.="perl $script_lib/Tools/write_excel/write_excel.pl -i $indir/newTranscript.Annotation.xls -o $indir/newTranscript.Annotation.xlsx\n";
$cmd.="perl $script_lib/Tools/write_excel/write_excel.pl -i $indir/annotation.summary.xls -o $indir/annotation.summary.xlsx\n";

print OUT "$cmd\n";

`bsub.sh anno \"sh $indir/anno.sh\"`;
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
		-i <input>	input file,
		-h		help

USAGE
	print $usage;
	exit;
}
