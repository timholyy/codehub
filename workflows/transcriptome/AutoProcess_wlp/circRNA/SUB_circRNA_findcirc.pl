#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use ScriptManager;

my $usage=<<"USAGE";

Usage:
	$0 <pipeline_config> <genome_config> 
	  <pipeline_config>: i.e. $Bin/bin/pipeline_config
	  <genome_config>:   i.e. $Bin/bin/genome_config

USAGE

my $linux_sys="YZ";

###########################################################################
if(@ARGV==0){die $usage};

#=====================================================================
#                     0. prepair script and data
#=====================================================================

# my $contrast_file=$config{"contrast_file"}[0];
#------------------- programe info ------------------------------------

my %pipeline_config=%{&Config($ARGV[0])};
my %genome_config=%{&Config($ARGV[1])};

my $ProgramDirectory=$pipeline_config{"ProgramDirectory"};
my $bamData=$pipeline_config{"bamData"};
my $Project_ID=$pipeline_config{"Project_ID"};
$linux_sys=$pipeline_config{"linux_sys"};

my $dir_circRNA_Bowtie="$ProgramDirectory/circRNA_Bowtie";

my $dir_design="$ProgramDirectory/design";
my ($file_bam,$all_sam,$fc_name)=&Design("ProgramDirectory",$ProgramDirectory,"bamData",$bamData);
my %file_bam=%{$file_bam};
my %all_sam=%{$all_sam};
my %fc_name=%{$fc_name};
$all_sam=(join(" ",(sort(keys %all_sam))));

my $tmp_sample=(sort(keys %file_bam))[0];

#------------------- genome info ------------------------------------
my $Genome=$genome_config{"Genome"};
my $Index2=$genome_config{"Index2"};
my $DNA_dir=$genome_config{"DNA_dir"};
my $GTF=$genome_config{"GTF"};
my $short=$genome_config{"short"};
my $RefcircRNA=$genome_config{"RefcircRNA"};
my $Annotation=$genome_config{"Annotation"};

#------------------- software and script directory ------------------------------------
my ($dir_python_find_circ,$dir_perl_circRNA,$dir_perl_TPM);
if($linux_sys eq "YZ1"){
	$dir_python_find_circ="/YZGROUP/personalbio/transcriptome/software/find_circ";
	$dir_perl_circRNA="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc";
	$dir_perl_TPM="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc";
}
if($linux_sys eq "240"){
	$dir_python_find_circ="/home/R05/software/find_circ";
	$dir_perl_circRNA="";
	$dir_perl_TPM="/home/Public/ScriptManager/lib/Expression/RNA_cal_tpm/";
}
if($linux_sys eq "YZ2"){
	$dir_python_find_circ="/PERSONALBIO/work/transcriptome/t00/software/biosoftware/find_circ";
	$dir_perl_circRNA="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/circRNA/bin";
	#$dir_perl_TPM="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc";
}

#------------------- circRNA perl script ------------------------------------

my $perl_bowtie_summary="$dir_perl_circRNA/bowtie_summary.pl";
my $perl_split_anchor="$dir_perl_circRNA/split_anchor.pl";
my $perl_find_anno_chr="$dir_perl_circRNA/find_anno_chr.pl";
my $perl_circrnaFA2="$dir_perl_circRNA/circrnaFA2.pl";

#my $perl_TPM="$dir_perl_TPM/RNA_cal_tpm/RNA_cal_tpm.pl";
my $perl_TPM="$Bin/bin/RNA_cal_tpm.pl";
my $awk_Info_circBseID="$dir_perl_circRNA/Info_circBseID.awk";
my $awk_Info_Anno="$dir_perl_circRNA/Info_Anno.awk";
my $awk_fa_circBseID="$dir_perl_circRNA/FA_circBseID.awk";
my $awk_exp_circBseID="$dir_perl_circRNA/Exp_circBseID.awk";
#my $perl_TPM="$SCRIPT_PATH->{'Expression-RNA_cal_tpm'}";

#=====================================================================
#                     1. get unmapped reads
#=====================================================================
&OutDir("$dir_circRNA_Bowtie");
print "$dir_circRNA_Bowtie\n";
my ($command_unmap,$command_anchors,$command_bowtie);
foreach my $sample (sort(keys %file_bam)) {
	my $map_bam=$file_bam{$sample};

	my $tmp_command_unmap="samtools view -bS -f 4 -o $dir_circRNA_Bowtie/$sample.unmapped.bam $map_bam";
	$command_unmap.=&ECHO($sample,$tmp_command_unmap);

	my $tmp_command_anchors="perl $perl_split_anchor $dir_circRNA_Bowtie/$sample.unmapped.bam $dir_circRNA_Bowtie/$sample.anchors.qfa $fc_name{$sample}";
	$command_anchors.=&ECHO($sample,$tmp_command_anchors);

	my $tmp_command_bowtie="bowtie2 --reorder --mm --score-min=C,-15,0 -p 16 -q -x $Index2 -U $dir_circRNA_Bowtie/$sample.anchors.qfa -S $dir_circRNA_Bowtie/$sample.sam 2> $dir_circRNA_Bowtie/$sample.bt2_secondpass.log";
	$command_bowtie.=&ECHO($sample,$tmp_command_bowtie);
}
&PRINT_COMMAND($command_unmap,"$dir_circRNA_Bowtie/","$Project_ID.unmap");
&PRINT_COMMAND($command_anchors,"$dir_circRNA_Bowtie/","$Project_ID.anchors");
&PRINT_COMMAND($command_bowtie,"$dir_circRNA_Bowtie/","$Project_ID.bowtie");


#=====================================================================
#                     2. summary bowtie and find circ
#=====================================================================

my $dir_circRNA_Find_circ="$ProgramDirectory/circRNA_Find_circ";
my $dir_circRNA_Expression="$ProgramDirectory/circRNA_Expression";

&OutDir($dir_circRNA_Find_circ);
print "$dir_circRNA_Find_circ\n";
&OutDir($dir_circRNA_Expression);
print "$dir_circRNA_Expression\n";
my $tmp_command_find_circ;
{
	$tmp_command_find_circ="perl $perl_bowtie_summary $dir_design/perl_bowtie_summary $dir_circRNA_Bowtie/Bowtie2_RNASeq_Map.txt\n";
	$tmp_command_find_circ.="grep '^\@' $dir_circRNA_Bowtie/$tmp_sample.sam > $dir_circRNA_Bowtie/head\n";
	$tmp_command_find_circ.="cat $all_sam | grep -v '^\@' > $dir_circRNA_Bowtie/all_sample.sam\n";
	$tmp_command_find_circ.="cat $dir_circRNA_Bowtie/head $dir_circRNA_Bowtie/all_sample.sam | python $dir_python_find_circ/find_circ.py -r $dir_design/find_circ_name -G $DNA_dir -p $short -s $dir_circRNA_Find_circ/sites.log > $dir_circRNA_Find_circ/sites.bed 2> $dir_circRNA_Find_circ/sites.reads\n";
	$tmp_command_find_circ.="grep circ $dir_circRNA_Find_circ/sites.bed | grep -v chrM | python $dir_python_find_circ/sum.py -2,3 | python $dir_python_find_circ/scorethresh.py -16 1 | python $dir_python_find_circ/scorethresh.py -15 2 | python $dir_python_find_circ/scorethresh.py -14 2 | python $dir_python_find_circ/scorethresh.py 7 2 | python $dir_python_find_circ/scorethresh.py 8,9 35 | python $dir_python_find_circ/scorethresh.py -17 100000 1> $dir_circRNA_Find_circ/circ_candidates.bed\n";
	$tmp_command_find_circ.="perl $perl_find_anno_chr $GTF $dir_circRNA_Find_circ/circ_candidates.bed $dir_design/find_circ_name $dir_circRNA_Find_circ/circRNA\n";
	$tmp_command_find_circ.="perl $perl_circrnaFA2 $Genome $dir_circRNA_Find_circ/circRNA.info $dir_circRNA_Find_circ/circRNA.fa\n";
	$tmp_command_find_circ.="awk '{OFS=FS=\"\\t\"}{print \$1,\$3,\$5,\$6,\$4}' $dir_circRNA_Find_circ/circRNA.info > $dir_circRNA_Find_circ/circRNA.position\n";

	$tmp_command_find_circ.="perl $perl_TPM $dir_circRNA_Find_circ/circRNA.exp $dir_circRNA_Expression/circRNA.TPM.xls $dir_circRNA_Expression/expression.txt\n";

	if($RefcircRNA eq "None"){
		$tmp_command_find_circ.="awk -f $awk_Info_Anno $Annotation $dir_circRNA_Find_circ/circRNA.info > $dir_circRNA_Find_circ/circRNA.info.txt\n";
	}elsif(-e $RefcircRNA){
		$tmp_command_find_circ.="awk -f $awk_Info_circBseID $RefcircRNA $dir_circRNA_Find_circ/circRNA.info|awk -f $awk_Info_Anno $Annotation - > $dir_circRNA_Find_circ/circRNA.info.txt\n";
		$tmp_command_find_circ.="awk -f $awk_fa_circBseID $dir_circRNA_Find_circ/circRNA.info.txt  $dir_circRNA_Find_circ/circRNA.fa >  $dir_circRNA_Find_circ/circRNA.fasta\n";
		$tmp_command_find_circ.="awk -f $awk_exp_circBseID $dir_circRNA_Find_circ/circRNA.info.txt  $dir_circRNA_Expression/expression.txt > $dir_circRNA_Expression/Expression.txt\n";
	}


}
&OutDir("$dir_circRNA_Find_circ/SH");
print "$dir_circRNA_Find_circ/SH\n";
open R,">$dir_circRNA_Find_circ/SH/$Project_ID.tmp_find_circ.sh";
print R "$tmp_command_find_circ\n";
close R;

my $command_find_circ="sh $dir_circRNA_Find_circ/SH/$Project_ID.tmp_find_circ.sh\n";
&PRINT_COMMAND($command_find_circ,"$dir_circRNA_Find_circ/","$Project_ID.find_circ");



#------------------- sub Function ------------------------------------

sub ECHO{
	my ($name,$command)=@_;
	my $sys_start="echo '[Start]\  Sample:$name at '  `date` ";
	my $sys_end="echo '[End]\  Sample:$name at '  `date` \n";
	$command="$sys_start && $command && $sys_end";
	#print "$sys_start   --   $sys_end\n";
	return($command);
}
sub PRINT_COMMAND{
	#($command_unmap,"$dir_circRNA_Bowtie/SH","$Project_ID.unmap");
	my ($command,$dir_out,$name)=@_;
	&OutDir("$dir_out/LOG");
	&OutDir("$dir_out/SH");
	
	open F,">$dir_out/SH/$name.sh";
	print F "$command";
	close F;
	my $run= "/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/Quick_Sbatch/Quick_Sbatch.pl -i $dir_out/SH/$name.sh -o $dir_out/LOG/$name.o -J $name > $dir_out/LOG/$name.log\n\n";
	#print "$run";
	#`$run`;
}

sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	if(-e $out_dir){
	#	$sys="rm -r $out_dir";
	}
	$sys.="\n mkdir $out_dir\nsleep 2";
	unless(-e $out_dir){system(`$sys`)};
}



sub Config{
	my $config_file=$_[0];
	my %config;
	print "[Read] $config_file\n";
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

sub Design{
	my %para=@_;
	my $ProgramDirectory=$para{ProgramDirectory};
	my $bamData=$para{bamData};
	
	my (%file_bam,%perl_bowtie_summary,%all_sam,%fc_name,%group_name,%group_PCA);

	&OutDir("$ProgramDirectory/design");

	open F,"$bamData";
	while (<F>) {
		next unless(/\S/);
		next if(/^\#/);
		chomp;
		my ($sample,$group,$fc_name,,$PCA,$map_bam)=split("\t",$_);
		$file_bam{$sample}=$map_bam;
		$perl_bowtie_summary{"$ProgramDirectory/circRNA_Bowtie/$sample.bt2_secondpass.log"}=1;
		$all_sam{"$dir_circRNA_Bowtie/$sample.sam"}=1;
		$fc_name{$sample}=$fc_name;
		$group_name{$sample}{$group}=1;
		$group_PCA{$sample}{$group}=1 if($PCA eq "Y");
	}
	close F;

	open R,">$ProgramDirectory/design/perl_bowtie_summary";
	map {print R $_."\n"} (sort(keys %perl_bowtie_summary));
	close R;

	open R,">$ProgramDirectory/design/find_circ_name";
	map {print R "$fc_name{$_}\t$_\n"} (sort(keys %fc_name));
	close R;

	open R,">$ProgramDirectory/design/group.txt";
	foreach my $sample (sort(keys %group_name)) {
		foreach my $group (sort(keys %{$group_name{$sample}})) {
			print R "$group\t$sample\n";
		}
	}
	close R;

	open R,">$ProgramDirectory/design/group.PCA.txt";
	foreach my $sample (sort(keys %group_PCA)) {
		foreach my $group (sort(keys %{$group_PCA{$sample}})) {
			print R "$group\t$sample\n";
		}
	}
	close R;

	return(\%file_bam,\%all_sam,\%fc_name);
}
