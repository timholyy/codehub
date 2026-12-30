#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($ncRNA_db,$arf,$dir_ncRNA,$config);
my ($Project_ID,$linux_sys);
GetOptions(
                "DB=s"=>\$ncRNA_db,
                "ARF=s"=>\$arf,
                "OD=s"=>\$dir_ncRNA,
                "C=s"=>\$config,

                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys
            );



my $usage=<<"USAGE";
	Usage:
	$0 -DB <ncRNA_db> -ARF <arf> -OD <dir_ncRNA> -C <config> -IP <linux_sys>
		<-DB> ncRNA_db
		<-ARF> 03_smallRNASeq/reads_collapsed_vs_genome.arf
		<-OD> out for ncRNA
		<-C> config

		<-P> Project_ID
		<-IP> 240,YZ1 or YZ2
USAGE

die $usage unless($ncRNA_db and $arf and $dir_ncRNA and $config and $linux_sys);
#my $piRBase="/home/R05/Database/piRNA/piRBase/gallus/piR_GalGal5.database";

$linux_sys=$linux_sys||"240";

#------------------- script ------------------------------------
my ($py_annotate_using_HTSeq,$R_sRNA_ncRNA_summary,$dir_script);
if($linux_sys eq "240"){
	$py_annotate_using_HTSeq="/home/R05/bin/miRNA/sRNA/sRNA_workflow/annotate_using_HTSeq.py";
	$R_sRNA_ncRNA_summary="/home/R05/bin/miRNA/sRNA/smallRNA/sRNA_ncRNA_summary.R";
	$dir_script="/home/R05/bin/miRNA/201901/script";
}
if($linux_sys eq "YZ2"){
	$dir_script="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/script";
	$py_annotate_using_HTSeq="$dir_script/annotate_using_HTSeq.py";
	$R_sRNA_ncRNA_summary="$dir_script/sRNA_ncRNA_summary.R";

}

#=====================================================================
#                     Main
#=====================================================================
my $tmp_command="\n";
$tmp_command.="python $py_annotate_using_HTSeq -d $ncRNA_db -a $arf -o $dir_ncRNA/ncRNA_annotation.txt\n\n";
$tmp_command.="Rscript $R_sRNA_ncRNA_summary $config $dir_ncRNA/ncRNA_annotation.txt $dir_ncRNA \n\n";
$tmp_command.="cut -f 1 $dir_ncRNA/ncRNA_annotation.txt > $dir_ncRNA/used_id\n\n";
$tmp_command.="perl $dir_script/sRNA_ncRNA_used_id.pl $dir_ncRNA/ncRNA_annotation.txt $dir_ncRNA\n\n";

&OutDir("$dir_ncRNA/SH");
open R,">$dir_ncRNA/SH/$Project_ID.tmp_getncRNA.sh";
print R "$tmp_command\n";
close R;

open R,">$dir_ncRNA/SH/$Project_ID.getncRNA.sh";
print R "sh $dir_ncRNA/SH/$Project_ID.tmp_getncRNA.sh";
close R;
#------------------- sub function ------------------------------------

sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system(`$sys`)};
}


