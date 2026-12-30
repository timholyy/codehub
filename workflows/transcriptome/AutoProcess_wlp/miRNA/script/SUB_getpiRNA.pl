#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($ProgramDirectory,$piRBase,$Project_ID,$linux_sys);
GetOptions(
                "D=s"=>\$ProgramDirectory,
                "DB=s"=>\$piRBase,
                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys
            );



my $usage=<<"USAGE";
	Usage:
	$0 -D <ProgramDirectory> -DB <piRBase> -P <Project_ID>
		<-D> ProgramDirectory
		<-DB> /home/R05/Database/piRNA/piRBase/gallus/piR_GalGal5.database

		<-P> Project_ID
		<-IP> 240,YZ1 or YZ2
USAGE

die $usage unless($ProgramDirectory and $piRBase);
#my $piRBase="/home/R05/Database/piRNA/piRBase/gallus/piR_GalGal5.database";

$linux_sys=$linux_sys||"240";

#------------------- script ------------------------------------
my ($py_annotate_using_HTSeq,$R_sRNA_piR_or_novel_annotation_summary);
if($linux_sys eq "240"){
	$py_annotate_using_HTSeq="/home/R05/bin/miRNA/sRNA/sRNA_workflow/annotate_using_HTSeq.py";
	$R_sRNA_piR_or_novel_annotation_summary="/home/R05/bin/miRNA/sRNA/smallRNA/sRNA_piR_or_novel_annotation_summary.R";
}
if($linux_sys eq "YZ2"){
        my $dir_script="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/script";

	$py_annotate_using_HTSeq="$dir_script/annotate_using_HTSeq.py";
	$R_sRNA_piR_or_novel_annotation_summary="$dir_script/sRNA_piR_or_novel_annotation_summary.R";
}

#------------------- directory ------------------------------------
my $dir_smallRNASeq="$ProgramDirectory/03_smallRNASeq";
my $dir_piRBase="$ProgramDirectory/05_piRNA";
my $dir_design="$ProgramDirectory/design";
&OutDir($dir_piRBase);
&OutDir("$dir_piRBase/SH");
#=====================================================================
#                     Main
#=====================================================================
my $tmp_command="\n";
$tmp_command.="python $py_annotate_using_HTSeq -d $piRBase -a $dir_smallRNASeq/reads_collapsed_vs_genome.arf -o $dir_piRBase/piR_annotation.txt_bak && less -S $dir_piRBase/piR_annotation.txt_bak|awk '{if(\$1 != sum){sum=\$1;print \$0}}' > $dir_piRBase/piR_annotation.txt && if test -e $dir_piRBase/piR_annotation.txt_bak;then rm -f $dir_piRBase/piR_annotation.txt_bak;fi\n\n";
$tmp_command.="Rscript $R_sRNA_piR_or_novel_annotation_summary $dir_design/config $dir_piRBase/piR_annotation.txt piR $dir_piRBase\n\n";
$tmp_command.="cut -f 1 $dir_piRBase/piR_annotation.txt > $dir_piRBase/used_id \n\n";

#print "$tmp_command\n";

open R,">$dir_piRBase/SH/$Project_ID.tmp_getpiRNA.sh";
print R "$tmp_command\n";
close R;
open R,">$dir_piRBase/SH/$Project_ID.getpiRNA.sh";
print R "sh $dir_piRBase/SH/$Project_ID.tmp_getpiRNA.sh";
close R;

#------------------- sub function ------------------------------------

sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system(`$sys`)};
}

