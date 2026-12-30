#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);

my $usage=<<"USAGE";

Usage:
	$0 <config> 
	  <config>: i.e. $Bin/pipeline.config $Bin/genome.config

USAGE


###########################################################################
if(@ARGV==0){die $usage};
my ($pipeline_config,$genome_config)=@ARGV;


#=====================================================================
#                     0. prepair script and data
#=====================================================================

#------------------- programe info -------------------------------------------------------------------
my %pipeline_config=%{&Config($ARGV[0])};
my %genome_config=%{&Config($ARGV[1])};

my $ProgramDirectory=$pipeline_config{"ProgramDirectory"};
my $linux_sys=$pipeline_config{"linux_sys"};
my $Project_ID=$pipeline_config{"Project_ID"};

my $script_config;
if($linux_sys eq "YZ2"){
	$script_config="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/script.config";
	&EFILE($script_config);
}
my %script_config=%{&Config("$script_config")};

my $adaptor=$pipeline_config{"adaptor"};
my $Data=$pipeline_config{"Data"};
my $venn_list=$pipeline_config{"venn_list"};
my $contrasts=$pipeline_config{"contrasts"};

my $Genome=$genome_config{"Genome"}||"-";
my $Index1=$genome_config{"Index1"};
my $Chromosome=$genome_config{"Chromosome"}||"-";
my $GTF=$genome_config{"GTF"}||"-";
my $Annotation=$genome_config{"Annotation"}||"-";
my $miRNATargetFA=$genome_config{"miRNATargetFA"}||"-";

my $mature=$genome_config{"mature"}||"-";
my $precurse=$genome_config{"precurse"}||"-";
my $piRBase=$genome_config{"piRBase"}||"-";
my $ncRNA_db=$genome_config{"ncRNA"}||"-";
my $repeat=$genome_config{"repeat"}||"-";

my $Kind=$genome_config{"Kind"}||"-";
my $short=$genome_config{"short"}||"-";


&EFILE("$Index1.rev.2.ebwt",$Chromosome,$mature,$precurse,$Annotation);

# $Kind,$miRNAtargetFA

#------------------- script info -------------------------------------------------------------------
my $DIR_SH_sRNA_flow=$script_config{"DIR_SH_sRNA_flow"};
my $dir_smallscript=$script_config{"dir_smallscript"};
my $dir_EXPscript=$script_config{"dir_EXPscript"};
my $dir_miRNA_target=$script_config{"dir_miRNA_target"};
my $BigNode=$script_config{"BigNode"};
my $smallNode=$script_config{"smallNode"};


my ($py_filter_data,$perl_SUB_expression,$perl_SUB_DESeq,$perl_fasta_name_subset);
{
	$py_filter_data="$DIR_SH_sRNA_flow/miRNASeqFilter.py";
	$perl_SUB_expression="$dir_EXPscript/SUB_expression.pl";
	$perl_SUB_DESeq="$dir_EXPscript/SUB_DESeq.pl";
	$perl_fasta_name_subset="$dir_smallscript/fasta_name_subset.pl";
}

my $dir_mature=$script_config{"dir_mature"};
my ($Metazoa_mature_FA);
if($Kind eq "Animal"){
	$Metazoa_mature_FA="$dir_mature/Metazoa/Metazoa_mature.fa";
}elsif($Kind eq "Plant"){
	$Metazoa_mature_FA="$dir_mature/Viridiplantae/Viridiplantae_mature.fa";
}

#------------------- directory -------------------------------------------------------------------
my $Cleandata_dir="$ProgramDirectory/02_Cleandata";
#my $Cleandata_dir="$ProgramDirectory/02_Cleandata_tmp";
my $smallRNASeq_dir="$ProgramDirectory/03_smallRNASeq";

my $dir_miRBase="$ProgramDirectory/04_miRBase";
my $piRNA_dir="$ProgramDirectory/05_piRNA";
my $ncRNA_dir="$ProgramDirectory/06_ncRNA";
my $repeat_dir="$ProgramDirectory/06_1_repeat";
my $gene_dir="$ProgramDirectory/06_2_gene";
my $novel_dir="$ProgramDirectory/07_novo";
my $summary_dir="$ProgramDirectory/08_summary";
my $dir_DESeq="$ProgramDirectory/09_DESeq";
my $dir_bias_family="$ProgramDirectory/10_bias_family";
my $dir_mRNA_miRNA="$ProgramDirectory/09_DESeq/target/miRNA_mRNA";

my $used_RNA="miRNA	$dir_miRBase/used_id\n";
$used_RNA.="piRNA	$piRNA_dir/used_id\n";
$used_RNA.="rRNA	$ncRNA_dir/rRNA.used_id\n";
$used_RNA.="snoRNA	$ncRNA_dir/snoRNA.used_id\n";
$used_RNA.="snRNA	$ncRNA_dir/snRNA.used_id\n";
$used_RNA.="tRNA	$ncRNA_dir/tRNA.used_id\n";
$used_RNA.="repeat	$repeat_dir/used_id\n";
$used_RNA.="gene	$gene_dir/used_id\n";
$used_RNA.="exon	$gene_dir/exon.used_id\n";
$used_RNA.="intron	$gene_dir/intron.used_id\n";
$used_RNA.="novo	$novel_dir/used_id\n";

my $design_dir="$ProgramDirectory/design";

&OutDir($Cleandata_dir);
print $Cleandata_dir,"\n";
&OutDir("$Cleandata_dir/SH");
print "$Cleandata_dir/SH\n";
&OutDir($design_dir);
print "$design_dir\n";
&OutDir("$dir_bias_family/edit");
print "$dir_bias_family/edit\n";
&OutDir("$dir_bias_family/bias");
print "$dir_bias_family/bias\n";
&OutDir("$dir_bias_family/family");
print "$dir_bias_family/family\n";
&OutDir("$dir_DESeq/SH");
print "$dir_DESeq/SH\n";
&OutDir("$summary_dir");
print "$summary_dir\n";
&OutDir("$dir_mRNA_miRNA");
print "$dir_mRNA_miRNA\n";
&OutDir("$ProgramDirectory/SH");
print "$ProgramDirectory/SH\n";
&DESIGN($ProgramDirectory,$Data);

open R1,">$ProgramDirectory/design/ncRNA_file";
print R1 "$used_RNA";
close R1;


# miRNA > piRNA > rRNA > tRNA > snRNA > snoRNA > repeat > exon > intron > novel miRNA
##===================================================
## 1. Get Cleandata
##===================================================
my $seg="#--------------------------------------------------------------\n";
my $tmp_command;
#------------------- clean data -------------------------------------------------------------------
$tmp_command.="\n$seg#$Cleandata_dir\n$seg";
{
	#my $tmp_command_this="python $py_filter_data -c $design_dir/config -a $adaptor -o $Cleandata_dir \n\n";
	#$tmp_command_this.="mv $Cleandata_dir/*_adapter_unmatch.fq $Cleandata_dir/*_low_quality.fq $Cleandata_dir/*_trimed.fq $Cleandata_dir\n\n";
	my $tmp_command_this= ($adaptor =~ /TGGAATTCTCGGGTGCCAAGG/ ? "sh /PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/sRNA_tools/biookit_miRNAfilter.sh -m 18 -M 36  -a $adaptor -c $design_dir/config -o $Cleandata_dir \n" : "python $py_filter_data -c $design_dir/config -a $adaptor -o $Cleandata_dir \n\n");

	open R, ">$Cleandata_dir/SH/$Project_ID.tmp_clean.sh";
	print R "$tmp_command_this\n";
	close R;

	open R, ">$Cleandata_dir/SH/$Project_ID.clean.sh";
	print R "sh $Cleandata_dir/SH/$Project_ID.tmp_clean.sh\n";
	close R;

	$tmp_command.=&TMP_CMD("sh $Cleandata_dir/SH/$Project_ID.clean.sh",$linux_sys,$Cleandata_dir,$Project_ID,"clean","No");

}

#------------------- process fastq -------------------------------------------------------------------
$tmp_command.="\n$seg#$ProgramDirectory/03_smallRNASeq\n$seg";
{
	my $tmp_command_this="perl $dir_smallscript/SUB_smallRNASeq.pl -D $ProgramDirectory -I $Index1 -C $Chromosome -P $Project_ID -IP $linux_sys";
	$tmp_command.=&TMP_CMD($tmp_command_this,$linux_sys,$smallRNASeq_dir,$Project_ID,"smallRNASeq","Yes");

}
#------------------- miRNA ---------------------------------------------------------------------------
$tmp_command.="\n$seg#$dir_miRBase\n$seg";
{
	#get miRNA
	my $tmp_command_this="perl $dir_smallscript/SUB_getmiRNA.pl -D $ProgramDirectory -M $mature -PR $precurse -P $Project_ID -IP $linux_sys";
	$tmp_command.=&TMP_CMD($tmp_command_this,$linux_sys,$dir_miRBase,$Project_ID,"getmiRNA");

	#miRNA expression
	$tmp_command_this="perl $perl_SUB_expression -E $dir_miRBase/CPM.txt -O $dir_miRBase/Picture -C $dir_miRBase/expression -T CPM -G $design_dir/group.PCA.txt -P $Project_ID -IP $linux_sys";
	$tmp_command.=&TMP_CMD($tmp_command_this,$linux_sys,"$dir_miRBase/Picture",$Project_ID,"expressionPicture");


	#DESeq
	$tmp_command.="\n$seg#$dir_DESeq\n$seg";
	$tmp_command_this="perl $perl_SUB_DESeq -OD $dir_DESeq -CT $contrasts -VENN $venn_list -RC $dir_miRBase/expression -EXP $dir_miRBase/CPM.txt -FG $design_dir/group.txt -ANN $Annotation -P $Project_ID -IP $linux_sys";

	open R, ">$dir_DESeq/SH/$Project_ID.DESeqthis.sh";
	print R "$tmp_command_this\n";
	close R;

	#print "sh $Cleandata_dir/SH/$Project_ID.DESeq.sh\n\n";
	$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,$dir_DESeq,$Project_ID,"DESeqthis","No");
	$tmp_command.=&TMP_CMD(" ",$linux_sys,$dir_DESeq,$Project_ID,"DESeqProcess","No");


	#target
	$tmp_command.="perl $perl_fasta_name_subset $dir_DESeq/tmp_DESeq/all_DESeq_list $mature $dir_mRNA_miRNA/miRNA_allDE.fa\n\n";

	$tmp_command_this="perl $dir_miRNA_target/miRNA_target.pl -K $Kind -S $dir_mRNA_miRNA/miRNA_allDE.fa -T $miRNATargetFA -LM $dir_DESeq/tmp_contrast_dir/list_file -OD $dir_mRNA_miRNA -IP $linux_sys -P $Project_ID ";

	$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,$dir_mRNA_miRNA,$Project_ID,"Target");

	#enrichment
	$tmp_command_this="perl $dir_miRNA_target/SUB_circRNA_Source.pl -OD $dir_DESeq/target -LS $dir_DESeq/tmp_contrast_dir/list_file -I $dir_mRNA_miRNA/miRNA_target.txt.gz -ANN $Annotation -SHORT $short -P $Project_ID -IP $linux_sys ";
	 $tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$dir_DESeq/target",$Project_ID,"source");

	
	$tmp_command.="\n$seg#$dir_bias_family/edit\n$seg";
	#10_bias_family
	$tmp_command_this="perl $dir_smallscript/SUB_miRNA_edit.pl -OD $dir_bias_family/edit/ -CD $design_dir -MRD $dir_miRBase/miRBase.mrd -IP $linux_sys  -P $Project_ID";
	$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$dir_bias_family/edit/",$Project_ID,"BaseEdit");
	

	$tmp_command.="Rscript $dir_smallscript/sRNA_plot_bias.R $dir_miRBase/expressed_miR.fa $dir_bias_family/bias \n\n";
	$tmp_command.="perl $dir_smallscript/sRNA_miR_family_analyse.pl $dir_miRBase/expressed_pre $dir_mature/miFam.dat $dir_bias_family/family/family.txt \n\n";

	$tmp_command_this="perl $dir_smallscript/SUB_miRNA_csv.pl -OD $dir_bias_family/conservation -A $Metazoa_mature_FA -E $dir_miRBase/expressed_miR.fa -S $short -P $Project_ID -IP $linux_sys";
	$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$dir_bias_family/conservation/",$Project_ID,"conversation");

}

#------------------- piRNA ---------------------------------------------------------------------------
$tmp_command.="\n$seg#$ProgramDirectory/05_piRNA\n$seg";
{
	if(($piRBase ne "-")and($piRBase ne "none")and($piRBase ne "NONE")and($piRBase ne "None")){
		&EFILE($piRBase);
		my $tmp_command_this="perl $dir_smallscript/SUB_getpiRNA.pl -D $ProgramDirectory -DB $piRBase -P $Project_ID -IP $linux_sys";
		$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$ProgramDirectory/05_piRNA/",$Project_ID,"getpiRNA");

	}
}

#------------------- ncRNA ---------------------------------------------------------------------------
$tmp_command.="\n$seg#$ncRNA_dir\n$seg";
{

	my $tmp_command_this="perl $dir_smallscript/SUB_getncRNA.pl -DB $ncRNA_db -ARF $ProgramDirectory/03_smallRNASeq/reads_collapsed_vs_genome.arf -OD $ProgramDirectory/06_ncRNA -C $design_dir/config -P $Project_ID -IP $linux_sys" ;
	$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$ProgramDirectory/06_ncRNA/",$Project_ID,"getncRNA");
}
#------------------- repeat ---------------------------------------------------------------------------
$tmp_command.="\n$seg#$repeat_dir\n$seg";
{
	my $tmp_command_this="perl $dir_smallscript/SUB_getRepeat.pl -ID $smallRNASeq_dir/ -CD $design_dir -OD $repeat_dir -DB $repeat -P $Project_ID -IP $linux_sys";
	$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$repeat_dir/",$Project_ID,"getRepeat");
}

# miRNA > piRNA > ncRNA( rRNA > tRNA > snRNA > snoRNA) > repeat > exon > intron > novel miRNA
#------------------- exon intron ---------------------------------------------------------------------------
$tmp_command.="\n$seg#$gene_dir\n$seg";
{
	#$tmp_command.="perl $dir_smallscript/SUB_getGene.pl -G $GTF -CD $design_dir -SD $smallRNASeq_dir -OD $gene_dir -KN $dir_miRBase/expression_analyses/expression_analyses_known/reads_collapsed.fa_mapped.arf,$piRNA_dir/piR_annotation.txt,$ncRNA_dir/ncRNA_annotation.txt,$repeat_dir/repeat_annotation.txt -P $Project_ID -IP $linux_sys\n";

	my $tmp_command_this="perl $dir_smallscript/SUB_getGenePy.pl -ARF $ProgramDirectory/03_smallRNASeq/reads_collapsed_vs_genome.arf -G $GTF -LF $design_dir/ncRNA_file -OD $gene_dir -IP $linux_sys -P $Project_ID";
	$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$gene_dir/",$Project_ID,"getGene");
}

#------------------- novel ---------------------------------------------------------------------------
$tmp_command.="\n$seg#$novel_dir\n$seg";
{
	my $tmp_command_this="perl $dir_smallscript/sRNA_getNovel.pl -LF $design_dir/ncRNA_file -ARF $ProgramDirectory/03_smallRNASeq/reads_collapsed_vs_genome.arf -OD $novel_dir -G $Genome -S $short -C $design_dir -IP $linux_sys -P $Project_ID";
	$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$novel_dir/",$Project_ID,"getNovo");

	$tmp_command_this="perl $perl_SUB_expression -E $novel_dir/CPM.txt -O $novel_dir/Picture -C $novel_dir/expression -T CPM -G $design_dir/group.PCA.txt -P $Project_ID -IP $linux_sys";
	$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$novel_dir/Picture",$Project_ID,"expressionPicture");

	&OutDir("$novel_dir/DESeq/SH");
	$tmp_command_this="perl $perl_SUB_DESeq -OD $novel_dir/DESeq -CT $contrasts -VENN $venn_list -RC $novel_dir/expression -EXP $novel_dir/CPM.txt -FG $design_dir/group.txt -ANN $Annotation -P $Project_ID -IP $linux_sys";
	open R, ">$novel_dir/DESeq/SH/$Project_ID.DESeq.sh";
	print R "$tmp_command_this\n";
	close R;
	$tmp_command.=&TMP_CMD("$tmp_command_this",$linux_sys,"$novel_dir/DESeq",$Project_ID,"DESeq","No");
	$tmp_command.=&TMP_CMD(" ",$linux_sys,"$novel_dir/DESeq",$Project_ID,"DESeqProcess","No");

}

#------------------- summary ---------------------------------------------------------------------------
$tmp_command.="\n$seg#$summary_dir\n$seg";
{
	$tmp_command.="perl $dir_smallscript/sRNA_summary.pl $ProgramDirectory/03_smallRNASeq/reads_collapsed.fa $design_dir/ncRNA_file $summary_dir \n\n";
}



# print "$tmp_command\n";


print "[SHELL DIR] $ProgramDirectory/SH/$Project_ID.tmp_pipeline.sh\n\n";
open R,">$ProgramDirectory/SH/$Project_ID.tmp_pipeline.sh";
print R "$tmp_command\n";
close R;

#------------------- sub function -------------------------------------------------------------------
sub TMP_CMD{
	my ($tmp_command_this,$linux_sys,$dir,$Project_ID,$step,$Run)=@_;
	$Run=$Run||"Yes";
	system($tmp_command_this) if($Run eq "Yes");
	my $tmp="#[PROGRAM] <<<<< $tmp_command_this >>>>>>>>>\n\n";
	$tmp.="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/Quick_Sbatch/Quick_Sbatch.pl -i $dir/SH/$Project_ID.$step.sh -J $Project_ID.$step -o $dir/LOG/ -n 2 -m 8GB \n\n" if($linux_sys eq "YZ2");
	$tmp.="sh $dir/SH/$Project_ID.$step.sh \n\n" if($linux_sys eq "240");
        $tmp=~s/-n 2 -m 8GB/-n 4 -m 8GB/ if($tmp=~/clean/);
        $tmp=~s/-n 2 -m 8GB/-n 4 -m 16GB/ if($tmp=~/smallRNASeq/);
        $tmp=~s/-n 2 -m 8GB/-n 1 -m 4GB/ if($tmp=~/expressionPicture/);
        $tmp=~s/-n 2 -m 8GB/-n 1 -m 4GB/ if($tmp=~/Target/);
	$tmp=~s/-n 2 -m 8GB/-n 4 -m 50GB/ if($tmp=~/piRNA/);
	#print "$tmp\n";
	return($tmp);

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
sub Config{
	my $config_file=$_[0];
	print "[READ CFG] $config_file\n";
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

sub DESIGN{
	my ($ProgramDirectory,$Data)=@_;

	my (%cfg1,%cfg2,%group_PCA,%group);
	open F,$Data;
	while (<F>) {
		next unless(/\S/);
		next if(/^\#/);
		chomp;
		my ($sample,$group,$chrct3,$PCA,$fq)=split(/\t/,$_);
		$cfg1{"$sample\t$fq\t$group\t$chrct3"}=1;
		$cfg2{"$ProgramDirectory/02_Cleandata/$sample.fq.gz\t$chrct3"}=1;
		$group{"$group\t$sample"}=1;
		if($PCA eq "Y"){
			$group_PCA{"$group\t$sample"}=1;
		}
	}
	close F;

	open R1,">$ProgramDirectory/design/config";
	map {print R1 $_."\n"}(sort(keys %cfg1));
	close R1;

	open R1,">$ProgramDirectory/design/config_mirdeep";
	map {print R1 $_."\n"}(sort(keys %cfg2));
	close R1;

	open R1,">$ProgramDirectory/design/group.PCA.txt";
	map {print R1 $_."\n"}(sort(keys %group_PCA));
	close R1;

	open R1,">$ProgramDirectory/design/group.txt";
	map {print R1 $_."\n"}(sort(keys %group));
	close R1;
}
sub EFILE{
	my @files=@_;
	foreach my $file(@files){
		unless(-e $file){
			die("[ ERROR ] Cannot find file $file\n");
		}
	}
}
