#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($TPM,$Picture,$ReadsCount,$kind,$file_group,$Project_ID,$linux_sys);
GetOptions(
                "E=s"=>\$TPM,
                "O=s"=>\$Picture,
                "C=s"=>\$ReadsCount,
                "T=s"=>\$kind,
                "G=s"=>\$file_group,
                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys
            );



my $usage=<<"USAGE";
	Usage:
	$0 -E <TPM/RPKM.xls> -O <PictureDirectory> -C <ReadsCount> -T <TPM/FPKM/CPM> -G <group.txt> -IP <240>
		<-E> expression file, RPKM.txt
		<-O> out directory, i.e. Picture/ 
		<-C> Readcount file, i.e. RPKM.txt
		<-T> normalization methods, i.e. TPM,RPKM,CPM
		<-G> group.txt,i.e. group.txt
		<-P> Project_ID
		<-IP> 240,YZ1 or YZ2
USAGE

die $usage unless($TPM and $Picture and $ReadsCount and $kind and $file_group and $Project_ID);

$linux_sys=$linux_sys||"YZ1";

my ($dir_script,$Rscript_density,$Rscript_cor_pearson,$Rscript_volin,$Rscript_PCA,$perl_exp_distribution,$Rscript_distribution_barplot,$perl_change_expression_matrix_to_upset,$Rscript_plot_upset);
if($linux_sys eq "240"){
	$dir_script="/home/Public/ScriptManager/lib/Expression/";
	$Rscript_density="$dir_script/density/density.r";
	$Rscript_cor_pearson="/data/working/R05/Report/19_PCA_correlation/cor/cor_pearson.r";
	$Rscript_volin="/home/R01/bin/tools/Plot/violin/violin.r";
	$Rscript_PCA="/data/working/R05/Report/19_PCA_correlation/PCA/PCA.r";
	$perl_exp_distribution="/home/R01/bin/New_pipeline/New_pipeline/Expression/exp_distribution.pl";
	$Rscript_distribution_barplot="/home/R01/bin/New_pipeline/New_pipeline/Expression/distribution_barplot.r";
	$perl_change_expression_matrix_to_upset="/home/R01/bin/tools/Upset/change_expression_matrix_to_upset.pl";
	$Rscript_plot_upset="/home/R01/bin/tools/Upset/plot_upset.R";
}
if($linux_sys eq "YZ1"){
	#$dir_script="";
	$Rscript_density="/YZGROUP/personalbio/transcriptome/work/jianj/bin/analysis_modules/Expression/density.r";
	$Rscript_cor_pearson="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/cor_pearson.r";
	$Rscript_volin="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/violin.r";
	$Rscript_PCA="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/PCA.r";
	$perl_exp_distribution="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/exp_distribution.pl";
	$Rscript_distribution_barplot="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/distribution_barplot.r";
	$perl_change_expression_matrix_to_upset="/home/R01/bin/tools/Upset/change_expression_matrix_to_upset.pl";
	$Rscript_plot_upset="/home/R01/bin/tools/Upset/plot_upset.R";
}


#=====================================================================
#                     Main
#=====================================================================

my $tmp_command;
$tmp_command.="Rscript $Rscript_density  -i $TPM -o $Picture --x_title_text 'log10( $kind )'\n";
$tmp_command.="Rscript $Rscript_cor_pearson $TPM $Picture\n";
$tmp_command.="Rscript $Rscript_volin  -i $TPM -o $Picture --y_title_text 'log10( $kind )'\n";
$tmp_command.="Rscript $Rscript_PCA $ReadsCount $file_group $Picture\n";
$tmp_command.="perl $perl_exp_distribution -i $TPM -o $Picture/\n";
#$tmp_command.="Rscript $Rscript_distribution_barplot $Picture/expression_distribution.txt $Picture/expression_distribution\n"; 
$tmp_command.="perl $perl_change_expression_matrix_to_upset -i $TPM -o $Picture/expression_matrix.txt\n\n";
$tmp_command.="Rscript $Rscript_plot_upset -i $Picture/expression_matrix.txt -o $Picture\n\n";
&OutDir("$Picture");
&OutDir("$Picture/SH");
open R,">$Picture/SH/$Project_ID.tmp_expressionPicture.sh";
print R "$tmp_command\n";
close R;

my $command="sh $Picture/SH/$Project_ID.tmp_expressionPicture.sh\n";
&PRINT_COMMAND($command,"$Picture/","$Project_ID.expressionPicture");


sub PRINT_COMMAND{
	#($command_unmap,"$dir_circRNA_Bowtie/SH","$Project_ID.unmap");
	my ($command,$dir_out,$name)=@_;
	&OutDir("$dir_out/LOG");
	&OutDir("$dir_out/SH");
	
	open F,">$dir_out/SH/$name.sh";
	print F "$command";
	close F;
	my $run= "Quick_Qsub.pl -i $dir_out/SH/$name.sh -o $dir_out/LOG/$name.o -name $name > $dir_out/LOG/$name.log\n\n";
	print "$run";
	#`$run`;
}

sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	if(-e $out_dir){
	#	$sys="rm -r $out_dir";
	}
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system(`$sys`)};
}
