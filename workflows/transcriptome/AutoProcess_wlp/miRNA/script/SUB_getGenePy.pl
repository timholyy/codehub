#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($arf,$ncRNA_file,$dir_out,$GTF);
my ($Project_ID,$linux_sys);
GetOptions(
                "ARF=s"=>\$arf,
                "G=s"=>\$GTF,
                "LF=s"=>\$ncRNA_file,
                "OD=s"=>\$dir_out,

                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys
            );



my $usage=<<"USAGE";
	Usage:
	$0 -ARF <arf> -G <GTF> -LF <ncRNA_file> -OD <dir_out> -IP <linux_sys>
		<-ARF> 03_smallRNASeq/reads_collapsed_vs_genome.arf
		<-G> GTF,contain gene and exon
		<-LF> design/ncRNA_file
		<-OD> dir for GeneAnnotation

		<-P> Project_ID
		<-IP> 240,YZ1 or YZ2
USAGE

die $usage unless($arf and $ncRNA_file and $dir_out and $GTF);

$linux_sys=$linux_sys||"240";

#----------------------- script ------------------------------------
my ($py_annotate_using_HTSeq,$R_sRNA_ncRNA_summary,$dir_script);
if($linux_sys eq "240"){
	$py_annotate_using_HTSeq="/home/R05/bin/miRNA/sRNA/sRNA_workflow/annotate_using_HTSeq.py";
	$R_sRNA_ncRNA_summary="/home/R05/bin/miRNA/sRNA/smallRNA/sRNA_ncRNA_summary.R";
	$dir_script="/home/R05/bin/miRNA/201901/script";
}
if($linux_sys eq "YZ2"){
	$dir_script="$Bin";
	$py_annotate_using_HTSeq="$dir_script/annotate_using_HTSeq.py";
	$R_sRNA_ncRNA_summary="$dir_script/sRNA_ncRNA_summary.R";
}	

#=====================================================================
#                     Main
#=====================================================================
my $tmp_command="\n";
$tmp_command.="perl $dir_script/exon_db.pl $GTF $dir_out/\n";
$tmp_command.="perl $dir_script/preARF.pl $arf $ncRNA_file gene $dir_out/forgene.arf\n";

$tmp_command.="python $py_annotate_using_HTSeq -d $dir_out/gene.db -a $dir_out/forgene.arf -o $dir_out/Gene_annotation.txt\n\n";
$tmp_command.="python $py_annotate_using_HTSeq -d $dir_out/exon.db -a $dir_out/forgene.arf -o $dir_out/Exon_annotation.txt\n\n";
$tmp_command.="perl $dir_script/sRNA_split_exon_intron.pl $dir_out/Exon_annotation.txt $dir_out/Gene_annotation.txt $dir_out  \n\n";
#$tmp_command.="cut -f 1 $dir_out/exon_intron_annotation.txt | uniq > $dir_out/used_id\n\n";

&OutDir("$dir_out/SH");
open R,">$dir_out/SH/$Project_ID.tmp_getGene.sh";
print R "$tmp_command\n";
close R;

open R,">$dir_out/SH/$Project_ID.getGene.sh";
print R "sh $dir_out/SH/$Project_ID.tmp_getGene.sh";
close R;
#------------------- sub function ------------------------------------

sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system(`$sys`)};
}


