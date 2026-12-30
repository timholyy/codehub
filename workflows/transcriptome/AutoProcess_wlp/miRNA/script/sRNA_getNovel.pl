#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($ncRNA_file,$arf,$out_dir,$genome,$short,$config);
my ($Project_ID,$linux_sys);
GetOptions(
                "LF=s"=>\$ncRNA_file,
                "ARF=s"=>\$arf,
                "OD=s"=>\$out_dir,
                "G=s"=>\$genome,
                "S=s"=>\$short,
                "C=s"=>\$config,

                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys
            );



my $usage=<<"USAGE";
	Usage:
	$0 -LF <ncRNA_file> -ARF <ARG> -OD <out_dir> -G <genome.fa> -S <short> -C <config>

		<-LF> ncRNA_file
		<-ARF> reads_collapsed_vs_genome.arf
		<-OD> dir for out
		<-G> genome.fa
		<-S> short name, i.e. hsa
		<C> dir for config

		<-P> Project_ID
		<-IP> 240,YZ1 or YZ2
USAGE

die $usage unless($ncRNA_file and $arf and $out_dir and $genome and $short and $config);

$linux_sys=$linux_sys||"240";

#------------------- script ------------------------------------
my ($dir_smallscript,$dir_s,$dir_sw,$dir_Exp);
if($linux_sys eq "240"){
	$dir_smallscript="/home/R05/bin/miRNA/201901/script";
	$dir_s="/home/R05/bin/miRNA/sRNA/smallRNA";
	$dir_sw="/home/R05/bin/miRNA/sRNA/small_wlp";
}
if($linux_sys eq "YZ2"){
	$dir_smallscript="$Bin";
	$dir_s="$Bin";
	$dir_sw="$Bin";
	$dir_Exp="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/Expression";
}

#=====================================================================
#                     Main
#=====================================================================
my $tmp_command="source ~/.bashrc\n\n";
$tmp_command.="perl $dir_smallscript/sRNA_prepare_files_for_mireap.pl $ncRNA_file $arf $out_dir \n\n";

# run mireap.pl
#$tmp_command.="mireap_modify.pl -i $out_dir/mireap.fa -m $out_dir/mireap.map -r $genome -o $out_dir/mireap_out -t $short  \n\n";
$tmp_command.="perl /PERSONALBIO/work/transcriptome/t00/software/biosoftware/mireap/mireap_0.2/bin/mireap_modify.pl -i $out_dir/mireap.fa -m $out_dir/mireap.map -r $genome -o $out_dir/mireap_out -t $short \n\n";

$tmp_command.="perl $dir_smallscript/sRNA_extract_novel_precursor.pl $out_dir/mireap_out/mireap-$short.aln  $out_dir//novo_precursor.fa \n\n";

$tmp_command.="perl $dir_smallscript/sRNA_extract_novel_mature.pl $out_dir/mireap_out/mireap-$short.gff $out_dir/\n\n";
#==
$tmp_command.="mkdir $out_dir/structure && cd $out_dir/structure && RNAfold <$out_dir/novo_precursor.fa >$out_dir/structure.txt \n\n";

$tmp_command.="cd $out_dir  && tar -zcvf structure.tar.gz structure \n\n";

$tmp_command.="Rscript $dir_sw/sRNA_filter_novel_miRNA_according_MFEI.R $out_dir/structure.txt 0.85 $out_dir  \n\n";

$tmp_command.="perl $dir_smallscript/sRNA_novel_miR_annotation.pl $out_dir/MFEI_0.85.id $out_dir/mireap_out/mireap-$short.aln $out_dir/novo_annotation.txt \n\n";

$tmp_command.="Rscript $dir_s/sRNA_piR_or_novel_annotation_summary.R $config/config $out_dir/novo_annotation.txt novo $out_dir  \n\n";

#miRNA expression
$tmp_command.="# expression\n";
$tmp_command.="perl $dir_smallscript/sRNA_novo_expression.pl $out_dir/novo_annotation.txt $config/config $out_dir/expression $out_dir/used_id\n\n";
$tmp_command.="perl $dir_smallscript/RNA_cal_tpm.pl  $out_dir/expression $out_dir/CPM.txt $out_dir/expression.txt\n\n";
#$tmp_command.="perl $dir_Exp/SUB_expression.pl -E $out_dir/CPM.txt -O $out_dir/Picture -C $out_dir/expression -T CPM -G $config/group.PCA.txt -P $Project_ID -IP $linux_sys\n\n";


&OutDir("$out_dir/SH");
open R,">$out_dir/SH/$Project_ID.tmp_getNovo.sh";
print R "$tmp_command\n";
close R;

open R,">$out_dir/SH/$Project_ID.getNovo.sh";
print R "sh $out_dir/SH/$Project_ID.tmp_getNovo.sh\n";
close R;

#------------------- sub Function ------------------------------------
sub NAME_LIST{
	my $file=$_[0];

	my %name_list;
	open F,"$file";
	while (<F>) {
		next if(/^\#/);
		next unless(/\S/);
		chomp;
		my ($name)=(split(/\t/,$_))[0];
		$name_list{$name}=1;
	}
	close F;
	return(\%name_list);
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


=cut


# get all reads name for known annotation
cut -f 1 /home/R05/bin/miRNA/Animal//06_ncRNA/ncRNA_annotation.txt /home/R05/bin/miRNA/Animal//05_piRNA/piR_annotation.txt /home/R05/bin/miRNA/Animal//04_miRBase/expression_analyses/expression_analyses_known/reads_collapsed.fa_mapped.arf |sort|uniq > /home/R05/bin/miRNA/Animal//07_novel/all_known_id

# Prepare file for mireap.pl
perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_prepare_files_for_mireap.pl /home/R05/bin/miRNA/Animal//07_novel/all_known_id /home/R05/bin/miRNA/Animal//03_smallRNASeq/reads_collapsed_vs_genome.arf /home/R05/bin/miRNA/Animal//07_novel 

# run mireap.pl
mireap_modify.pl -i /home/R05/bin/miRNA/Animal//07_novel/mireap.fa -m /home/R05/bin/miRNA/Animal//07_novel/mireap.map -r /home/Public/Database/genome/Human_38.92/DNA/Homo_sapiens.GRCh38.noSpace.fa -o /home/R05/bin/miRNA/Animal//07_novel/mireap_out -t csi 

# get precursor and mature sequences for novel miRNA 
perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_extract_novel_precursor.pl /home/R05/bin/miRNA/Animal//07_novel/mireap_out/mireap-*.aln 1> /home/R05/bin/miRNA/Animal//07_novel/novel_precursor.fa 

cat /home/R05/bin/miRNA/Animal//07_novel/mireap_out/mireap-*.gff |awk '{if($3~/^mature/) print $9}'|sed 's/;/ /g'|awk '{print $1,$4}'|sed 's/ID=/>/'|sed 's/Seq=//'|awk '{print $1,"\n",$2}'|sed 's/ //'> /home/R05/bin/miRNA/Animal//07_novel/novel_mature.fa

mkdir /home/R05/bin/miRNA/Animal//07_novel/structure && cd /home/R05/bin/miRNA/Animal//07_novel/structure && RNAfold </home/R05/bin/miRNA/Animal//07_novel/novel_precursor.fa >/home/R05/bin/miRNA/Animal//07_novel/structure.txt

cd /home/R05/bin/miRNA/Animal//07_novel  && tar -zcvf structure.tar.gz structure

Rscript /home/R05/bin/miRNA/sRNA/small_wlp/sRNA_filter_novel_miRNA_according_MFEI.R /home/R05/bin/miRNA/Animal//07_novel/structure.txt 0.85 /home/R05/bin/miRNA/Animal//07_novel 

perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_novel_miR_annotation.pl /home/R05/bin/miRNA/Animal//07_novel/MFEI_0.85.id /home/R05/bin/miRNA/Animal//07_novel/mireap_out/mireap-*.aln 1>  /home/R05/bin/miRNA/Animal//07_novel/novel_annotation.txt 

Rscript /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_piR_or_novel_annotation_summary.R /home/R05/bin/miRNA/Animal//design/config /home/R05/bin/miRNA/Animal//07_novel/novel_annotation.txt novel /home/R05/bin/miRNA/Animal//07_novel 

