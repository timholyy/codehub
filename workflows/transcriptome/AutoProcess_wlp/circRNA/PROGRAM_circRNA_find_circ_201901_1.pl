#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);

my $usage=<<"USAGE";

Usage:
	$0 <config> 
	  <config>: i.e. $Bin/pipeline_config.txt $Bin/genome_config.txt

USAGE


###########################################################################
if(@ARGV==0){die $usage};
my ($pipeline_config,$genome_config)=@ARGV;


#=====================================================================
#                     0. prepair script and data
#=====================================================================

#------------------- programe info ------------------------------------
my %pipeline_config=%{&Config($ARGV[0])};
my %genome_config=%{&Config($ARGV[1])};

my $ProgramDirectory=$pipeline_config{"ProgramDirectory"};
my $bamData=$pipeline_config{"bamData"};
my $Project_ID=$pipeline_config{"Project_ID"};
my $linux_sys=$pipeline_config{"linux_sys"};
my $contrasts=$pipeline_config{"contrasts"};
my $venn_list=$pipeline_config{"venn_list"};
my $DEmiRNA_list=$pipeline_config{"DEmiRNA_list"};

my $Chromosome=$genome_config{"Chromosome"};
my $Annotation=$genome_config{"Annotation"};
my $short=$genome_config{"short"};
my $miRNA=$genome_config{"miRNA"};
my $Kind=$genome_config{"Kind"};
my $cytoBand=$genome_config{"cytoBand"};

my $dir_circRNA_Find_circ="$ProgramDirectory/circRNA_Find_circ";
my $dir_circRNA_Expression="$ProgramDirectory/circRNA_Expression";
my $dir_design="$ProgramDirectory/design";
my $dir_circRNA_DESeq="$ProgramDirectory/circRNA_DESeq";
my $dir_circRNA_mRNA="$ProgramDirectory/circRNA_mRNA";
my $dir_circRNA_miRNA="$ProgramDirectory/circRNA_miRNA";

&OutDir("$ProgramDirectory");
&OutDir("$ProgramDirectory/SH");
&OutDir("$ProgramDirectory/LOG");
&OutDir("$dir_circRNA_DESeq/SH");

#------------------- script info ------------------------------------
my $smallNode="Batch2";
my $BigNode="Batch2";

my ($dir_pipeline,$perl_DESeq_Anno);
my ($dir_Exp,$dir_target_Enrichment);
if($linux_sys eq "240") {
}
if($linux_sys eq "YZ1") {
	$dir_pipeline="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH";
	$perl_DESeq_Anno="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/DESeq_Anno.pl";
}
if($linux_sys eq "YZ2") {
	$dir_pipeline="$Bin/";
	$dir_Exp="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/Expression/";
	$dir_target_Enrichment="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA_target/";
	$perl_DESeq_Anno="$dir_Exp/DESeq_Anno.pl";
}
#=====================================================================
#                     Main
#=====================================================================

my $tmp_command;
my $tmp_command_this="perl $dir_pipeline/SUB_circRNA_findcirc.pl $pipeline_config $genome_config";
$tmp_command.=&TMP_CMD($tmp_command_this,$linux_sys,"$ProgramDirectory/circRNA_Bowtie/",$Project_ID,"unmap","Yes");
$tmp_command.=&TMP_CMD("",$linux_sys,"$ProgramDirectory/circRNA_Bowtie/",$Project_ID,"anchors","No");
$tmp_command.=&TMP_CMD("",$linux_sys,"$ProgramDirectory/circRNA_Bowtie/",$Project_ID,"bowtie","No");
$tmp_command.=&TMP_CMD("",$linux_sys,"$ProgramDirectory/circRNA_Find_circ/",$Project_ID,"find_circ","No","large");



$tmp_command_this="perl $dir_Exp/SUB_expression.pl -E $dir_circRNA_Expression/circRNA.TPM.xls -O $dir_circRNA_Expression/Picture -C $dir_circRNA_Find_circ/circRNA.exp -T TPM -G $dir_design/group.PCA.txt -P $Project_ID -IP $linux_sys";

$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$dir_circRNA_Expression/Picture/",$Project_ID,"expressionPicture","Yes");

$tmp_command_this="perl $dir_pipeline/SUB_circRNA_Plot.pl -D $ProgramDirectory -C $Chromosome -P $Project_ID -IP $linux_sys";

$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$dir_circRNA_Expression/",$Project_ID,"circRNAPlot","Yes");


$tmp_command_this="perl $dir_Exp/SUB_DESeq.pl -OD $dir_circRNA_DESeq -CT $contrasts -VENN $venn_list -RC $dir_circRNA_Find_circ/circRNA.exp -EXP $dir_circRNA_Expression/circRNA.TPM.xls -FG $dir_design/group.txt -ANN $Annotation -P $Project_ID -IP $linux_sys";

open R, ">$dir_circRNA_DESeq/SH/$Project_ID.DESeqthis.sh";
print R "$tmp_command_this\n";
close R;

$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$dir_circRNA_DESeq/",$Project_ID,"DESeqthis","No");
$tmp_command.=&TMP_CMD("",$linux_sys,"$dir_circRNA_DESeq/",$Project_ID,"DESeqProcess","No");

$tmp_command.="perl $perl_DESeq_Anno -OD $dir_circRNA_DESeq/DESeq_Results/ -FS $dir_circRNA_DESeq/tmp_contrast_dir/DESeq_file -ANN $dir_circRNA_Find_circ/circRNA.info.txt -T circRNA -POS $dir_circRNA_Find_circ/circRNA.position -CB $cytoBand\n\n";

#$tmp_command.="perl $dir_pipeline/SUB_circRNA_Target.pl -OD $dir_circRNA_DESeq -CT $contrasts -RC $dir_circRNA_Find_circ/circRNA.exp -EXP $dir_circRNA_Expression/circRNA.TPM.xls -FG $dir_design/group.txt -P $Project_ID -IP $linux_sys\n\n";

$tmp_command_this="perl $dir_target_Enrichment/SUB_circRNA_Source.pl -OD $dir_circRNA_mRNA -LS $dir_circRNA_DESeq/tmp_contrast_dir/list_file -I $dir_circRNA_Find_circ/circRNA.info -ANN $Annotation -SHORT $short -P $Project_ID -IP $linux_sys";

$tmp_command.="$tmp_command_this\n\n";
$tmp_command.=&TMP_CMD("",$linux_sys,"$dir_circRNA_mRNA/",$Project_ID,"source","No");

$tmp_command_this="perl $dir_target_Enrichment/miRNA_target.pl -K $Kind -S $miRNA -T $dir_circRNA_Find_circ/circRNA.fa -L $dir_circRNA_DESeq/tmp_contrast_dir/list_file -LM $DEmiRNA_list -OD $dir_circRNA_miRNA -P $Project_ID  -IP $linux_sys";

$tmp_command.="$tmp_command_this\n\n";
$tmp_command.=&TMP_CMD("",$linux_sys,"$dir_circRNA_miRNA/",$Project_ID,"Target","No");

open R,">$ProgramDirectory/SH/$Project_ID.tmp_pipeline.sh";
print R "$tmp_command\n";
close R;

my $command="sh $ProgramDirectory/SH/$Project_ID.tmp_pipeline.sh\n";
&PRINT_COMMAND($command,"$ProgramDirectory/","$Project_ID.pipeline");

sub Config{
	my $config_file=$_[0];
	my %config;
	open F,$config_file;
	while (<F>){
		next if(/^\$\$/); # start in $$
		next unless(/\S/); # start in space
		next if(/^\#/); # start in #
		s/^\s*//g; # delete space in start
		s/\s*$//g; # delete space in end
		s/\s*=\s*/=/g; # delete space near =
		my @d=split(/\=/,$_);
		my @group=split(/\s+/,$d[1]);
		if(scalar(@group)==1){
			$config{$d[0]}=$group[0];
		}elsif(scalar(@group)==0){
			print "[PARA] no parameter for $d[0]\n";
		}else{
			$config{$d[0]}=\@group;
		}
	}
	close F;
	return(\%config);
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
sub PRINT_COMMAND{
	#($command_unmap,"$dir_circRNA_Bowtie/SH","$Project_ID.unmap");
	my ($command,$dir_out,$name)=@_;
	&OutDir("$dir_out/LOG");
	&OutDir("$dir_out/SH");
	
	open F,">$dir_out/SH/$name.sh";
	print F "$command";
	close F;
	my $run= "perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/Quick_Sbatch/Quick_Sbatch.pl -i $dir_out/SH/$name.sh -o $dir_out/LOG/$name.o -J $name > $dir_out/LOG/$name.log\n\n";
	print "$run";
	#`$run`;
}
sub TMP_CMD{
	my ($tmp_command_this,$linux_sys,$dir,$Project_ID,$step,$Run,$large)=@_;
	&OutDir("$dir/LOG");
	$Run=$Run||"Yes";
	$large=$large||"small";
	system($tmp_command_this) if($Run eq "Yes");
	$tmp_command_this=~s/^\s+$//g;
	my $tmp="";
	$tmp="#[PROGRAM] <<<<< $tmp_command_this >>>>>>>>>\n\n" if(length($tmp_command_this)>0);
	if($large eq "large"){
		$tmp.="perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/Quick_Sbatch/Quick_Sbatch.pl -i $dir/SH/$Project_ID.$step.sh -J $Project_ID.$step -o $dir/LOG/ -n 4 -m 50G -p $BigNode \n\n" if($linux_sys eq "YZ2");
	}else{
		$tmp.="perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/Quick_Sbatch/Quick_Sbatch.pl -i $dir/SH/$Project_ID.$step.sh -J $Project_ID.$step -o $dir/LOG/ -n 4 -p $smallNode \n\n" if($linux_sys eq "YZ2");
	
	}
	$tmp.="sh $dir/SH/$Project_ID.$step.sh \n\n" if($linux_sys eq "240");

	#print "$tmp\n";
	return($tmp);

}
