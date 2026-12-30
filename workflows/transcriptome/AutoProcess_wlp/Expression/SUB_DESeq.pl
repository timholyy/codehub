#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;
use ScriptManager;

my ($dir_DESeq,$contrasts,$ReadsCount,$venn_list,$expression,$file_group,$Project_ID);
my ($linux_sys,$sys_tmp);
GetOptions(
                "OD=s"=>\$dir_DESeq,
                "CT=s"=>\$contrasts,
                "RC=s"=>\$ReadsCount,
                "EXP=s"=>\$expression,
                "FG=s"=>\$file_group,
                "VENN=s"=>\$venn_list,
				
                "P=s"=>\$Project_ID,
               # "IP=s"=>\$linux_sys,
                "TEST=s"=>\$sys_tmp

            );



my $usage=<<"USAGE";
	Usage:
	$0 -OD <dir_DESeq> -CT <contrasts> -RC <ReadsCount> -VENN <venn_list> -EXP <RPKM.xls> -FG <file_group> 
		<-OD> out directory \for DESeq
		<-CT> contrasts file,contain: ctrl case
		<-RC> Reads Count files
		<-VENN> venn_list
		<-EXP> Normalization expression
		<-FG> file group.txt:contain: group sample
		#<-POS> position, contain:GeneID,chromosome,Start,End,Strand

		<-P> Project_ID, default: test
		#<-IP> 240,YZ1 or YZ2, default: YZ1

		<-TEST> default:Y, give N if U had DESeq and just test other step 
USAGE

die $usage unless($dir_DESeq and $contrasts and $ReadsCount and $expression and $file_group );

$Project_ID=$Project_ID||"Test";
$linux_sys=$linux_sys||"YZ1";

#------------------- circRNA perl script ------------------------------------

my ($Rscript_V_MA,$perl_DEG_stat,$Rscript_heatmap,$perl_make_deseq_matrix_to_upset,$Rscript_UpSet,$Rscript_venn_list);
{
	$perl_DEG_stat=$SCRIPT_PATH->{'DE-DEG_count'};
	$Rscript_V_MA=$SCRIPT_PATH->{'DE-volcano_MA'};
	$Rscript_heatmap=$SCRIPT_PATH->{'DE-heatmap'};
	$perl_make_deseq_matrix_to_upset=$SCRIPT_PATH->{'DE-make_deseq_matrix_to_upset'};
	$Rscript_UpSet=$SCRIPT_PATH->{'DE-plot_upset'};
	$Rscript_venn_list=$SCRIPT_PATH->{'DE-venn_list'};
}
=cut
	my ($Rscript_V_MA,$perl_DEG_stat,$Rscript_heatmap,$perl_make_deseq_matrix_to_upset,$Rscript_UpSet,$Rscript_venn_list);
	if($linux_sys eq "YZ1"){
		$Rscript_V_MA="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA/bin/V_MA.R";
		$perl_DEG_stat="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/DEG_count.pl";
		$Rscript_heatmap="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/heatmap_name.R";
		$perl_make_deseq_matrix_to_upset="/YZGROUP/personalbio/transcriptome/work/shenl/bin/tools/Upset/make_deseq_matrix_to_upset.pl";
		$Rscript_UpSet="/YZGROUP/personalbio/transcriptome/work/shenl/bin/tools/Upset/plot_upset.R";
		$Rscript_venn_list="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/venn_list.R";
		#$awk_DESeq_position="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/DESeq_position.awk";
	}
	if($linux_sys eq "240"){
		# $Rscript_V_MA="/home/R05//bin/circRNA/bin/V_MA.R";
		# $perl_DEG_stat="/home/R05/bin/miRNA/201901/script/DEG_count.pl";
		# $Rscript_heatmap="/home/R01/bin/New_pipeline/New_pipeline/Heatmap/heatmap_name.R";
		# $perl_make_deseq_matrix_to_upset="/home/R01/bin/tools/Upset/make_deseq_matrix_to_upset.pl";
		# $Rscript_UpSet="/home/R01/bin/tools/Upset/plot_upset.R";
		# $Rscript_venn_list="/home/R05/bin/miRNA/201901/script/venn_list.R";
		#$awk_DESeq_position="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/DESeq_position.awk";
	}
=cut
#=====================================================================
#                     Main
#=====================================================================
&OutDir("$dir_DESeq/");
&OutDir("$dir_DESeq/SH");
&OutDir("$dir_DESeq/LOG");
&OutDir("$dir_DESeq/tmp_DESeq");
&OutDir("$dir_DESeq/DESeq");
&OutDir("$dir_DESeq/V_MA");
&OutDir("$dir_DESeq/Heatmap");
&OutDir("$dir_DESeq/tmp_contrast_dir");
&OutDir("$dir_DESeq/Venn");

#------------------- DESeq ------------------------------------

my $flag_name=$ReadsCount;
$flag_name=~s/.*\///g;
my ($CONTRAST,$DESeq_file,$count_contrasts)=&CONTRAST($contrasts,"$dir_DESeq",$flag_name,$file_group);
my %contrasts=%{$CONTRAST};
my $command;

$sys_tmp=$sys_tmp||"Y";
foreach my $ctrl (sort(keys %contrasts)) {
	foreach my $case (sort(keys %{$contrasts{$ctrl}})) {
		print "# [ DESeq ] $ctrl vs. $case\n";
		my $DESeq_command="/PERSONALBIO/work/transcriptome/t00/software/biosoftware/Trinity/trinityrnaseq_r20140717/Analysis/DifferentialExpression/run_DE_analysis.pl --matrix $ReadsCount --method DESeq --samples_file $file_group --min_rowSum_counts 1 --contrasts $dir_DESeq/tmp_contrast_dir/$ctrl\_vs_$case --output $dir_DESeq/tmp_DESeq/$ctrl\_vs_$case\n";

		&RM("$dir_DESeq/tmp_DESeq/$ctrl\_vs_$case") if($sys_tmp eq "Y");
		$command.="$DESeq_command\n";
		print "$DESeq_command\n\n";
		system($DESeq_command) if($sys_tmp eq "Y");

		if(-e "$dir_DESeq/tmp_DESeq/$ctrl\_vs_$case/$flag_name.$ctrl\_vs_$case.DESeq.DE_results"){
			my $command_cp="cp $dir_DESeq/tmp_DESeq/$ctrl\_vs_$case/$flag_name.$ctrl\_vs_$case.DESeq.DE_results $dir_DESeq/DESeq\n";
			$command.="$command_cp\n";
			print "$command_cp\n\n";
			system($command_cp) if($sys_tmp eq "Y");
		}else{

			my $tmp_DESeq_command="/PERSONALBIO/work/transcriptome/t00/software/biosoftware/Trinity/trinityrnaseq_r20140717/Analysis/DifferentialExpression/run_DE_analysis.pl --matrix $ReadsCount --method DESeq --samples_file $file_group --min_rowSum_counts 1 --contrasts $dir_DESeq/tmp_contrast_dir/$ctrl\_vs_$case --DESEQ_fitType local --output $dir_DESeq/tmp_DESeq/$ctrl\_vs_$case\_local\n";

			&RM("$dir_DESeq/tmp_DESeq/$ctrl\_vs_$case\_local") if($sys_tmp eq "Y");
			$command.="$tmp_DESeq_command\n";
			print "$tmp_DESeq_command\n\n";
			system($tmp_DESeq_command) if($sys_tmp eq "Y");

			if(-e "$dir_DESeq/tmp_DESeq/$ctrl\_vs_$case\_local/$flag_name.$ctrl\_vs_$case.DESeq.DE_results"){
				my $command_cp="cp $dir_DESeq/tmp_DESeq/$ctrl\_vs_$case\_local/$flag_name.$ctrl\_vs_$case.DESeq.DE_results $dir_DESeq/DESeq\n";
				$command.="$command_cp\n";
				print "$command_cp\n\n";
				system($command_cp) if($sys_tmp eq "Y");
			}else{
				die "[ERROR] DESeq wrong for $ctrl\_vs_$case\n\n";
			}
		}
	}
}

&PRINT_JUST_COMMAND($command,"$dir_DESeq/","$Project_ID.DESeq");

#------------------- V_MA,heatmap,venn ------------------------------------

my $tmp_command;
$tmp_command.="Rscript $Rscript_V_MA $dir_DESeq/tmp_contrast_dir/DESeq_file $dir_DESeq/V_MA\n";
$tmp_command.="perl $perl_DEG_stat $dir_DESeq/DESeq $flag_name $dir_DESeq/tmp_DESeq $dir_DESeq/Venn\n";
$tmp_command.="perl $perl_make_deseq_matrix_to_upset  -i $dir_DESeq/tmp_contrast_dir/DESeq_file -o $dir_DESeq/tmp_contrast_dir/deseq_matrix_to_upset\n" if($count_contrasts>1);
$tmp_command.="Rscript $Rscript_UpSet  -i $dir_DESeq/tmp_contrast_dir/deseq_matrix_to_upset -o $dir_DESeq/Venn\n" if($count_contrasts>1);
$tmp_command.="Rscript $Rscript_heatmap -l $dir_DESeq/tmp_DESeq/all_DESeq_list -exp $expression -prefix $dir_DESeq/Heatmap/ALL -sample $file_group -trend\n";

#my ($tmp_heatmap_command,$tmp_position_command);
my ($tmp_heatmap_command)="\n";
if($count_contrasts>1){
	foreach my $ctrl (sort(keys %contrasts)) {
		foreach my $case (sort(keys %{$contrasts{$ctrl}})) {
			print "# [ Heatmap ] $ctrl vs. $case\n";
			$tmp_heatmap_command.="Rscript $Rscript_heatmap -l $dir_DESeq/tmp_DESeq/$ctrl\_vs_$case.list -exp $expression -prefix $dir_DESeq/Heatmap/$ctrl\_vs_$case -sample $dir_DESeq/tmp_contrast_dir/$ctrl\_vs_$case.sample\n";
			#$tmp_position_command.="awk -f $awk_DESeq_position $position $dir_DESeq/DESeq/$flag_name.$ctrl\_vs_$case.DESeq.DE_results > $dir_DESeq/tmp_DESeq/$ctrl\_vs_$case.position\n";
		}
	}
}
$tmp_command.="$tmp_heatmap_command";
#$tmp_command.="$tmp_position_command";
if(-e "$venn_list"){
	open F,$venn_list;
	while (<F>) {
		chomp;
		next if(/^\#/);
		next unless(/\S/);
		s/^\s*//g;
		s/\s*$//g;
		s/ +/ /g;
		# print "$_\n\n";
		s/ /.list /g;
		my $files="$_.list";
		$tmp_command.="cd $dir_DESeq/tmp_DESeq/ && Rscript $Rscript_venn_list $files $dir_DESeq/Venn\n";
	}
	close F;
}
print "$tmp_command\n";

&PRINT_JUST_COMMAND($tmp_command,"$dir_DESeq/","$Project_ID.DESeqProcess");
#------------------- sub Function ------------------------------------
sub CONTRAST{
	my ($contrasts,$dir_DESeq,$flag_name,$file_group,)=@_;
	
	my %group;
	open F,$file_group;
	while (<F>) {
		next unless(/\S/);
		next if(/^\#/);
		chomp;
		my ($group,$sample)=split("\t",$_);
		$group{$group}{$sample}=1;
	}
	close F;
	my (%contrasts,%file_contrasts,$DESeq_file,$count_contrasts);

	open RL,">$dir_DESeq/tmp_contrast_dir/list_file";
	open RD,">$dir_DESeq/tmp_contrast_dir/DESeq_file";
	open F,"$contrasts";
	while (<F>) {
		next if(/^\#/);
		next unless(/\S/);
		chomp;
		my ($ctrl,$case)=split("\t",$_);
		$contrasts{$ctrl}{$case}=1;
		$count_contrasts++;
		my $file_contrasts="$ctrl\_vs_$case";
		$DESeq_file.=" $dir_DESeq/DESeq/$flag_name.$ctrl\_vs_$case.DESeq.DE_results";
		print RD "$file_contrasts\t$dir_DESeq/DESeq/$flag_name.$ctrl\_vs_$case.DESeq.DE_results\n";
		print RL "$file_contrasts\t$dir_DESeq/tmp_DESeq/$ctrl\_vs_$case.list\n";

		open R,">$dir_DESeq/tmp_contrast_dir/$file_contrasts";
		print R "$ctrl\t$case\n";
		close R;

		open R,">$dir_DESeq/tmp_contrast_dir/$file_contrasts.sample";
		map {print R "$ctrl	$_\n"} (sort(keys %{$group{$ctrl}}));
		map {print R "$case	$_\n"} (sort(keys %{$group{$case}}));
		close R;
	}
	close F;
	close RD;
	close RL;
	
	return(\%contrasts,$DESeq_file,$count_contrasts);

}
sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	if(-e $out_dir){
	#	$sys="rm -r $out_dir";
	}
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system($sys)};
}

sub RM{
	my $out_dir=$_[0];
	my $sys="";
	if(-e $out_dir){
		$sys.="\n rm -r $out_dir";
	}
		print "$sys\n";
		system($sys);
}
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
sub PRINT_JUST_COMMAND{
	my ($command,$dir_out,$name)=@_;
	&OutDir("$dir_out/LOG");
	&OutDir("$dir_out/SH");
	
	open F,">$dir_out/SH/$name.sh";
	print F "$command";
	close F;
	# my $run= "Quick_Qsub.pl -i $dir_out/SH/$name.sh -o $dir_out/LOG/$name.o -name $name > $dir_out/LOG/$name.log\n\n";
	# print "$run";
	#`$run`;

}
