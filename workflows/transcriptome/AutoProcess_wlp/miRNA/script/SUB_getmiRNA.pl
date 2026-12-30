#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($mature,$precurse,$ProgramDirectory,$Project_ID,$linux_sys);
GetOptions(
                "D=s"=>\$ProgramDirectory,
                "M=s"=>\$mature,
                "PR=s"=>\$precurse,
                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys
            );



my $usage=<<"USAGE";
	Usage:
	$0 -D <ProgramDirectory> -M <mature> -PR <precurse> -P <Project_ID>
		<-D> ProgramDirectory
		<-M> aaa_mature.fa
		<-PR> aaa_precurse.fa

		<-P> Project_ID
		<-IP> 240,YZ1 or YZ2
USAGE

die $usage unless($ProgramDirectory and $mature and $precurse);

$linux_sys=$linux_sys||"240";

#------------------- script ------------------------------------
my ($perl_sRNA_split_unique_reads,$perl_sRNA_split_distribution_in_genome,$Rscript_sRNA_miR_summary,$Rscript_sRNA_prepare_file_for_DE,$perl_extract_fasta);
if($linux_sys eq "240"){
	my $SH_sRNA_dir="/home/R05/bin/miRNA/sRNA/smallRNA";
	my $SH_wlp_sRNA_dir="/home/R05/bin/miRNA/sRNA/small_wlp";
	$perl_sRNA_split_unique_reads="$SH_sRNA_dir/sRNA_split_unique_reads.pl";
	$perl_sRNA_split_distribution_in_genome="$SH_wlp_sRNA_dir/sRNA_split_distribution_in_genome.pl";
	$Rscript_sRNA_miR_summary="/home/R05/bin/miRNA/sRNA/smallRNA/sRNA_miR_summary.R";
	$Rscript_sRNA_prepare_file_for_DE="/home/R05/bin/miRNA/201901/script/sRNA_prepare_file_for_DE.R";
	$perl_extract_fasta="/home/R05/bin/miRNA/201901/script/extract_fasta.pl";
}
if($linux_sys eq "YZ2"){
	my $SH_sRNA_dir="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/script";
	$perl_sRNA_split_unique_reads="$SH_sRNA_dir/sRNA_split_unique_reads.pl";
	$perl_sRNA_split_distribution_in_genome="$SH_sRNA_dir/sRNA_split_distribution_in_genome.pl";
	$Rscript_sRNA_miR_summary="$SH_sRNA_dir/sRNA_miR_summary.R";
	$Rscript_sRNA_prepare_file_for_DE="$SH_sRNA_dir/sRNA_prepare_file_for_DE.R";
	$perl_extract_fasta="$SH_sRNA_dir/extract_fasta.pl";
}


#------------------- directory ------------------------------------
my $dir_Cleandata="$ProgramDirectory/02_Cleandata";
my $dir_smallRNASeq="$ProgramDirectory/03_smallRNASeq";
my $dir_miRBase="$ProgramDirectory/04_miRBase";
my $dir_design="$ProgramDirectory/design";
&OutDir($dir_smallRNASeq);
&OutDir($dir_miRBase);
&OutDir("$dir_miRBase/SH");
#=====================================================================
#                     Main
#=====================================================================
#my ($mature,$precurse,$ProgramDirectory,$);
my $tmp_command="\n";
$tmp_command.="cd $dir_miRBase && quantifier.pl -p $precurse -m $mature -r $dir_smallRNASeq/reads_collapsed.fa -y known && tar -zcvf known_miRNA_pdfs.tar.gz expression_known.html pdfs_known && rm -r pdfs_known && mv $dir_miRBase/expression_analyses/expression_analyses_known/miRBase.mrd $dir_miRBase/\n\n";

# summary
$tmp_command.="Rscript $Rscript_sRNA_miR_summary $dir_design/config $dir_miRBase/miRNAs_expressed_all_samples_known.csv $dir_miRBase/expression_analyses/expression_analyses_known/reads_collapsed.fa_mapped.arf $dir_miRBase/\n\n";

#--------------------------------------
# Get file: expressed_pre, expression,CPM.txt,expressed_miR
$tmp_command.="Rscript $Rscript_sRNA_prepare_file_for_DE $dir_miRBase/miRNAs_expressed_all_samples_known.csv $dir_design/config $dir_miRBase\n\n";
$tmp_command.="perl $perl_extract_fasta $dir_miRBase/expressed_miR $mature $dir_miRBase/expressed_miR.fa\n\n";

$tmp_command.="cut -f 1 $dir_miRBase/expression_analyses/expression_analyses_known/reads_collapsed.fa_mapped.arf > $dir_miRBase/used_id";

# print "$tmp_command\n";

open R,">$dir_miRBase/SH/$Project_ID.tmp_getmiRNA.sh";
print R "$tmp_command\n";
close R;

open R,">$dir_miRBase/SH/$Project_ID.getmiRNA.sh";
print R "sh $dir_miRBase/SH/$Project_ID.tmp_getmiRNA.sh\n";
close R;
#------------------- sub function ------------------------------------
sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	if(-e $out_dir){
	#	$sys="rm -r $out_dir";
	}
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system(`$sys`)};
}
