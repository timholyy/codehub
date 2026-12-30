#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use ScriptManager;

my $usage=<<"USAGE";
  Usage:
        $0 <config>
          <config>: i.e. $Bin/config

USAGE

my $dir_EXP="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/Expression";
my $perl_SUB_expression="$dir_EXP/SUB_expression.pl";
my $perl_SUB_DESeq="$dir_EXP/SUB_DESeq.pl";
my $perl_DESeq_Anno="$dir_EXP/DESeq_Anno.pl";

if(@ARGV==0){die $usage};
my %config=%{&Config($ARGV[0])};

#=================================
# config parameters
my $Project_ID=$config{"Project_ID"}[0];
my $ProgramDirectory=$config{"ProgramDirectory"}[0];
my $Annotation=$config{"Annotation"}[0];
my $protein_list=$config{"protein_list"}[0];
my $Data=$config{"Data"}[0];
my $VENN=$config{"VENN"}[0];


my ($Samples,$Groups,$fq1,$fq2)=&Data($Data);

my @Ctrl=@{$config{"Ctrl"}};
my @Case=@{$config{"Case"}};

my $gi=$config{"gi"}[0];
my $stranded=$config{"stranded"}[0];
my $Genome=$config{"Genome"}[0];
my $Index2=$config{"Index2"}[0];
my $GTFBed=$config{"GTFBed"}[0];
my $GTF=$config{"GTF"}[0];
my $GTF2=$config{"GTF2"}[0];
my $PPI=$config{"PPI"}[0];
my $cytoBand=$config{"cytoBand"}[0];
my $Chromosome=$config{"Chromosome"}[0];

my $gene_name=$config{"gene_name"}[0];
my $RockhopperDir=$config{"RockhopperDir"}[0];
my $chr=$config{"chr"}[0];
my $annoDB=$config{"annoDB"}[0];

#=================================
# results directory
my $map_dir=$ProgramDirectory."/03_Map";
my $Expression_dir=$ProgramDirectory."/04_Expression";
my $DESeq_dir=$ProgramDirectory."/05_DESeq";
#my $Enrichment_dir=$ProgramDirectory."/06_Enrichment";
my $SNP_dir=$ProgramDirectory."/07_SNP";
my $RP_dir=$ProgramDirectory."/08_Rockhopper";
my $design_dir="$ProgramDirectory/design";
my $SH_dir="$ProgramDirectory/SH";
&OutDir($map_dir);
&OutDir($Expression_dir);
&OutDir($DESeq_dir);
&OutDir("$DESeq_dir/Enrichment");
#&OutDir($Enrichment_dir);
&OutDir($SNP_dir);
&OutDir($RP_dir);
&OutDir($design_dir);
&OutDir($SH_dir);

#=================================
# deisgn files
my $sample_group="$design_dir/sample_group";
my $Sample_list="$ProgramDirectory/design/Sample_list";
my $Clean_Map_File="$design_dir/Clean_Map_File";
&Sample_Group($Samples,$ProgramDirectory);

my $group_file="$design_dir/group.txt";
my $RPKM_file="$design_dir/RPKM.txt";
my $contrast="$design_dir/contrast.txt";
my $DESeq_File="$design_dir/DESeq_file";
&Group_File($Samples,$Groups,$group_file);
&Contrast_File(\@Ctrl,\@Case,$contrast);
&DESeqFile(\@Ctrl,\@Case,$group_file,$ProgramDirectory);


#1.analysis,SAM,BAM,BAMSort,BamStat,MapGene,MapQC,MapExp
&BAM($Index2,$Data,$map_dir,$SH_dir,$Genome,$stranded);

#
#&SUMMARY($SH_dir);
&Expression($ProgramDirectory,$Annotation,$protein_list,$Project_ID);

&Results($ProgramDirectory);

sub Results{
	my $ProgramDirectory=$_[0];

	&OutDir("$ProgramDirectory/Results");
	&OutDir("$ProgramDirectory/Results/01_Rawdata");
	&OutDir("$ProgramDirectory/Results/02_Genome");
	&OutDir("$ProgramDirectory/Results/03_Map");
	&OutDir("$ProgramDirectory/Results/03_Map/BAM");
	&OutDir("$ProgramDirectory/Results/03_Map/GeneCoverage");
	&OutDir("$ProgramDirectory/Results/03_Map/ReadDistribution");
	&OutDir("$ProgramDirectory/Results/03_Map/Saturation");
	&OutDir("$ProgramDirectory/Results/04_Expression");
	&OutDir("$ProgramDirectory/Results/05_DESeq");
	&OutDir("$ProgramDirectory/Results/05_DESeq/DESeq");
	&OutDir("$ProgramDirectory/Results/05_DESeq/Heatmap");
	&OutDir("$ProgramDirectory/Results/05_DESeq/V_MA");
	&OutDir("$ProgramDirectory/Results/05_DESeq/Enrichment");
	&OutDir("$ProgramDirectory/Results/05_DESeq/PPI");
	&OutDir("$ProgramDirectory/Results/06_Structure");
	&OutDir("$ProgramDirectory/Results/06_Structure/SNP");
	&OutDir("$ProgramDirectory/Results/06_Structure/Operons");
	&OutDir("$ProgramDirectory/Results/06_Structure/Antisense");
	#&OutDir("$ProgramDirectory/Results/06_Structure/IntaRNA");
	&OutDir("$ProgramDirectory/Results/06_Structure/Novol");
	&OutDir("$ProgramDirectory/Results/06_Structure/sRNA");
	&OutDir("$ProgramDirectory/Results/06_Structure/UTR");
	my $sys="perl $Bin/bin/Clean_Map_data_self.pl -i $Clean_Map_File -O $map_dir/Summary\n";
	$sys.="perl $Bin/bin/excel.pl -i $Annotation -o $ProgramDirectory/Results/02_Genome/Annotation.xlsx\n";
	$sys.="cp $Annotation $ProgramDirectory/Results/02_Genome/\n";
	$sys.="perl $Bin/bin/Stat_Annotation_Genome.pl -i $Annotation -o $ProgramDirectory/Annotation.summary.txt\n";
	$sys.="perl $Bin/bin/excel.pl -i $ProgramDirectory/Annotation.summary.txt -o  $ProgramDirectory/Results/02_Genome/Annotation.summary.xlsx -col_num 2\n";
	$sys.="cp $ProgramDirectory/Annotation.summary.txt $ProgramDirectory/Results/02_Genome/\n";

	$sys.="perl $Bin/bin/excel.pl -i $ProgramDirectory/03_Map/Summary/Raw_data.txt -o  $ProgramDirectory/Results/01_Rawdata/Raw_data.xlsx -col_num 2,3\n";
	$sys.="perl $Bin/bin/excel.pl -i $ProgramDirectory/03_Map/Summary/Clean_data.txt -o  $ProgramDirectory/Results/01_Rawdata/Clean_data.xlsx -col_num 2,3\n";
	$sys.="cp $ProgramDirectory/03_Map/Summary/Raw_data.txt $ProgramDirectory/03_Map/Summary/Clean_data.txt $ProgramDirectory/Results/01_Rawdata/\n";
	$sys.="\nperl $Bin/bin/excel.pl -i $ProgramDirectory/03_Map/Summary/MapCount.txt -o  $ProgramDirectory/Results/03_Map/MapCount.xlsx -col_num 2,3,5,7\n";
	$sys.="perl $Bin/bin/excel.pl -i $ProgramDirectory/03_Map/Summary/MapGene.txt -o  $ProgramDirectory/Results/03_Map/MapGene.xlsx -col_num 1,2,5,7,9,11,13,15\n";
	$sys.="cp $ProgramDirectory/03_Map/Summary/MapGene.txt $ProgramDirectory/03_Map/Summary/MapCount.txt $ProgramDirectory/Results/03_Map/\n";

	$sys.="cp $ProgramDirectory/03_Map/MapQC/*geneBodyCoverage.curves.p* $ProgramDirectory/Results/03_Map/GeneCoverage\n";
	$sys.="cp $ProgramDirectory/03_Map/MapQC/*read_distribution.p* $ProgramDirectory/Results/03_Map/ReadDistribution\n";
	$sys.="cp $ProgramDirectory/03_Map/MapQC/*aturation.p* $ProgramDirectory/Results/03_Map/Saturation\n";
	#$sys.="cp $ProgramDirectory/03_Map/BAM/*bam $ProgramDirectory/Results/03_Map/ReadDistribution\n";

	$sys.="awk '{FS=OFS=\"\\t\"}NR==FNR{Name[\$1]=\$7;Symbol[\$1]=\$16}FNR!=NR{if(FNR==1){\$1=\"Gene\\tID\\tName\";print \$0}else{name=Name[\$1];symbol=Symbol[\$1];\$1=\$1\"\\t\"name\"\\t\"symbol;;print \$0}}' $Annotation $ProgramDirectory/04_Expression/Expression.xls > $ProgramDirectory/Results/04_Expression/Expression.txt\n";
	$sys.="\nperl $Bin/bin/excel.pl -i $ProgramDirectory/Results/04_Expression/Expression.txt -o  $ProgramDirectory/Results/04_Expression/Expression.xlsx -col_num 5,7,9,11,13,15,17,19,21,23,25,27,29,31,33,35,37,39,41,43,45,47,49,51,53,55,57,59,61,63,65,67,69,71,73,75,77,79,81,83,85,87,89,91,93,95,97,99,101,103,105,107,109,111,113,115,117,119,121,123,125,127,129,131,133,135,137,139,141,143,145,147,149,151,153,155,157,159,161,163,165,167,169,171,173,175,177,179,181,183,185,187,189,191,193,195,197,199,201\n";
	$sys.="cp -r $ProgramDirectory/04_Expression/Picture $ProgramDirectory/Results/04_Expression/\n";

	open F,"$ProgramDirectory/design/contrast.txt";
	my $sys_addName;
	my $sys_cpGOKEGG;
	while (<F>) {
		next unless(/\S/);
		chomp;
		my ($g1,$g2)=split(/\t/,$_);
		#$sys_addName.="awk '{FS=OFS=\"\\t\"}FNR==NR{Name[\$1]=\$7;Symbol[\$1]=\$16}FNR!=NR{if(FNR==1){\$1=\"Gene\\tID\\tName\";\$3=\"$g1\";\$4=\"$g2\";print \$0}else{\$1=\$1\"\\t\"Name[\$1]\"\\t\"Symbol[\$1];print \$0}}' $Annotation $ProgramDirectory/05_DESeq/tmp_DESeq/$g1\_vs_$g2.mRNA.DESeq_results.txt > $ProgramDirectory/Results/05_DESeq/DESeq/$g1\_vs_$g2.mRNA.DESeq_results.txt\n";
		# $sys_addName.="perl $Bin/bin/excel.pl -i $ProgramDirectory/Results/05_DESeq/DESeq/$g1\_vs_$g2.mRNA.DESeq_results.txt -o $ProgramDirectory/Results/05_DESeq/DESeq/$g1\_vs_$g2.mRNA.DESeq_results.xlsx\n";
		
		$sys_addName.="perl $Bin/bin/excel.pl -i $ProgramDirectory/05_DESeq/Enrichment/$g1\_vs_$g2/DESeq.$g1\_vs_$g2.xls -o $ProgramDirectory/Results/05_DESeq/DESeq/$g1\_vs_$g2.DESeq_results.xlsx\n";
		$sys_addName.="cp $ProgramDirectory/05_DESeq/Enrichment/$g1\_vs_$g2/DESeq.$g1\_vs_$g2.xls $ProgramDirectory/Results/05_DESeq/DESeq/$g1\_vs_$g2.DESeq_results.txt\n";

		$sys_cpGOKEGG.="perl $Bin/bin/excel.pl -i $ProgramDirectory/05_DESeq/Enrichment/$g1\_vs_$g2/GO_enrichment.xls -o $ProgramDirectory/Results/05_DESeq/Enrichment/$g1\_vs_$g2.GO_enrichment.xlsx\n";
		$sys_cpGOKEGG.="perl $Bin/bin/excel.pl -i $ProgramDirectory/05_DESeq/Enrichment/$g1\_vs_$g2/KEGG_enrichment.xls -o $ProgramDirectory/Results/05_DESeq/Enrichment/$g1\_vs_$g2.KEGG_enrichment.xlsx\n";
		$sys_cpGOKEGG.="cp $ProgramDirectory/05_DESeq/Enrichment/$g1\_vs_$g2/richfactor.pdf $ProgramDirectory/Results/05_DESeq/Enrichment/$g1\_vs_$g2.richfactor.pdf\n";
		#$sys_cpGOKEGG.="cp $ProgramDirectory/05_DESeq/Enrichment/$g1\_vs_$g2/richfactor.pdf.png $ProgramDirectory/Results/05_DESeq/Enrichment/$g1\_vs_$g2.richfactor.pdf.png\n";
		
	}
	close F;
	$sys.="\n".$sys_addName;
	$sys.="cp $ProgramDirectory/05_DESeq/Heatmap/list/*venn*p* $ProgramDirectory/Results/05_DESeq/DESeq\n";
	$sys.="perl $Bin/bin/excel.pl -i $ProgramDirectory/05_DESeq/Heatmap/DEG_count.txt -o $ProgramDirectory/Results/05_DESeq/DESeq/DEG_count.xlsx\n";
	$sys.="cp $ProgramDirectory/05_DESeq/Heatmap/DEG_count.txt $ProgramDirectory/Results/05_DESeq/DESeq/\n";
 
	#$sys.="\ncp -r $ProgramDirectory/05_DESeq/V_MA/*pdf $ProgramDirectory/05_DESeq/V_MA/*png $ProgramDirectory/Results/05_DESeq/V_MA\n";
	$sys.="\ncp -r $ProgramDirectory/05_DESeq/V_MA/*pdf $ProgramDirectory/Results/05_DESeq/V_MA\n";
	#$sys.="cp -r $ProgramDirectory/05_DESeq/Heatmap/*pdf $ProgramDirectory/05_DESeq/Heatmap/*png $ProgramDirectory/Results/05_DESeq/Heatmap\n";
	$sys.="cp -r $ProgramDirectory/05_DESeq/Heatmap/*pdf $ProgramDirectory/Results/05_DESeq/Heatmap\n";

	$sys.="\n$sys_cpGOKEGG";

	$sys.="sed -i 's/|//g' $ProgramDirectory/07_SNP/result/snp.xls $ProgramDirectory/07_SNP/result/indel.xls\n";
	$sys.="sed -i 's/gi[0-9]*ref//g' $ProgramDirectory/07_SNP/result/snp.xls $ProgramDirectory/07_SNP/result/indel.xls\n";
	$sys.="\nperl $Bin/bin/excel.pl -i $ProgramDirectory/07_SNP/result/indel.xls -o $ProgramDirectory/Results/06_Structure/SNP/indel.xlsx\n"; 
	$sys.="perl $Bin/bin/excel.pl -i $ProgramDirectory/07_SNP/result/snp.xls -o $ProgramDirectory/Results/06_Structure/SNP/snp.xlsx\n"; 
	$sys.="cp $ProgramDirectory/07_SNP/result/indel.xls $ProgramDirectory/07_SNP/result/snp.xls $ProgramDirectory/07_SNP/result/result.stat.txt $ProgramDirectory/Results/06_Structure/SNP/\n";
	#$sys.="cp  $ProgramDirectory/07_SNP/result/result.stat.txt $ProgramDirectory/07_SNP/result/*.pdf $ProgramDirectory/07_SNP/result/*.png $ProgramDirectory/Results/06_Structure/SNP/\n"; 
	$sys.="cp  $ProgramDirectory/07_SNP/result/result.stat.txt $ProgramDirectory/07_SNP/result/*.pdf $ProgramDirectory/Results/06_Structure/SNP/\n";

	$sys.="\nperl $Bin/bin/excel.pl -i $ProgramDirectory/08_Rockhopper/Operons/Operons.txt -o  $ProgramDirectory/Results/06_Structure/Operons/Operons.xlsx  -col_num 2,3\n";
	$sys.="\nperl $Bin/bin/excel.pl -i $ProgramDirectory/08_Rockhopper/TSS_TTS/TSS_TTS.txt -o  $ProgramDirectory/Results/06_Structure/Operons/TSS_TTS.xlsx -col_num 1,2\n";
	$sys.="cp $ProgramDirectory/08_Rockhopper/Operons/Operons.txt $ProgramDirectory/08_Rockhopper/TSS_TTS/TSS_TTS.txt $ProgramDirectory/Results/06_Structure/Operons/\n";

	$sys.="\nperl $Bin/bin/excel.pl -i $ProgramDirectory/08_Rockhopper/Antisense/antisense_transcript.txt -o  $ProgramDirectory/Results/06_Structure/Antisense/Antisense_transcript.xlsx -col_num 3,4,6\n";
	$sys.="cp $ProgramDirectory/08_Rockhopper/Antisense/antisense_transcript.txt $ProgramDirectory/Results/06_Structure/Antisense/\n";

	$sys.="\nperl $Bin/bin/excel.pl -i $ProgramDirectory/08_Rockhopper/Novol/novol_transcript.txt -o  $ProgramDirectory/Results/06_Structure/Novol/Novol_transcript.xlsx -col_num 3,4,6\n";
	$sys.="cp $ProgramDirectory/08_Rockhopper/Novol/novol_transcript.txt $ProgramDirectory/Results/06_Structure/Novol/\n";

	#$sys.="\nperl $Bin/bin/excel.pl -i $ProgramDirectory/08_Rockhopper/TSS_TTS/TSS_TTS.txt -o  $ProgramDirectory/Results/06_Structure/TSS_TTS/TSS_TTS.xlsx -col_num 1,2\n";

	$sys.="\ncp -r $ProgramDirectory/08_Rockhopper/sRNA/RNAPredict_transcript.fa  $ProgramDirectory/08_Rockhopper/sRNA/Structrue $ProgramDirectory/Results/06_Structure/sRNA\n";
	$sys.="\ncp $ProgramDirectory/08_Rockhopper/sRNA/RNAPredict_transcript.fa $ProgramDirectory/Results/06_Structure/sRNA\n";
	$sys.="\nperl $Bin/bin/excel.pl -i $ProgramDirectory/08_Rockhopper/UTR/UTR.txt -o  $ProgramDirectory/Results/06_Structure/UTR/UTR.xlsx -col_num 2,3,6\n";
	$sys.="\ncp $ProgramDirectory/08_Rockhopper/UTR/UTR.txt $ProgramDirectory/Results/06_Structure/UTR/\n";

	$sys.="\nperl $Bin/bin/excel.pl -i $ProgramDirectory/08_Rockhopper/UTR/terminators.txt -o  $ProgramDirectory/Results/06_Structure/UTR/Terminators.xlsx -col_num 3,4\n";
	$sys.="\n\n\nperl $Bin/bin/excel.pl -i $ProgramDirectory/08_Rockhopper/UTR/ELPH_report.txt -o  $ProgramDirectory/Results/06_Structure/UTR/ELPH_report.xlsx -col_num 2\n";
	#$sys.="\ncp $ProgramDirectory/08_Rockhopper/UTR/terminators.txt $ProgramDirectory/08_Rockhopper/UTR/ELPH_report.txt $ProgramDirectory/08_Rockhopper/UTR/up25.fa $ProgramDirectory/08_Rockhopper/To_194_ELPH.sh $ProgramDirectory/Results/06_Structure/UTR/\n";

	open SH1,">$ProgramDirectory/SH/LOG/08_Results.sh";
	print SH1 $sys;
	close SH1;
}

sub SUMMARY{
	my $SH_dir=$_[0];
	&OutDir("$map_dir/Summary");
	open SH ,">$SH_dir/07_Summary.sh";
	my $sys="perl $Bin/bin/Clean_Map_data_self.pl -i $Clean_Map_File -O $map_dir/Summary\n";
	print SH $sys;
	close SH;
}

sub Data{
	my $data=$_[0];
	my (@sample,@group,@fq1,@fq2);
	open F,$data;
	while (<F>) {
		next unless(/\S/);
		chomp;
		my($sample,$group,$fq1,$fq2)=split(/\t/,$_);
		push @sample,$sample;
		push @group,$group;
		push @fq1,$fq1;
		push @fq2,$fq2;
	}
	close F;
	return(\@sample,\@group,\@fq1,\@fq2);
}

sub BAM{
	my $Index2=$_[0];
	my $Data=$_[1];
	my $map_dir=$_[2];
	my $SH_dir=$_[3];
	my $Genome=$_[4];
	my $species_strand=$_[5];	
	my $LOG_dir=$SH_dir."/LOG";
	my $LOG_OUT_dir=$SH_dir."/OUT";
	my $SAM_dir=$map_dir."/SAM";
	my $BAM_dir=$map_dir."/BAM";
	my $BAMSort_dir=$map_dir."/BAMSort";
	my $BamStat_dir=$map_dir."/BamStat";
	my $MapGene_dir=$map_dir."/MapGene";
	my $MapQC_dir=$map_dir."/MapQC";
	my $MapExp_dir=$map_dir."/MapExp";
	&OutDir($LOG_dir);
	&OutDir($LOG_OUT_dir);
	&OutDir($map_dir);
	#&OutDir($SAM_dir);
	&OutDir($BAMSort_dir);
	&OutDir($BAM_dir);
	&OutDir($BamStat_dir);
	&OutDir($MapGene_dir);
	&OutDir($MapQC_dir);
	&OutDir($MapExp_dir);

	my $SAM_sys;
	my $BAMpost_sys0;
	my $BAMpost_sys1;
	my $BAMpost_sys2;
	my $BAMQC_sys;
	my $MapExp_sys;
	my @SNP_bams;
	my %fastq;
	my %bam;
	open F,$Data;
	while (<F>) {
		next unless(/\S/);
		chomp;
		my($sample,$group,$fq1,$fq2)=split(/\t/,$_);
		$fastq{$group}{"$fq1%$fq2"}=1;
		$bam{$group}{"$BAM_dir/$sample.bam"}=1;
		
		#$SAM_sys.="bsub -q VIP_p -R \"affinity[thread(16)]\" -o $LOG_OUT_dir/$sample.%J.o -e $LOG_OUT_dir/$sample.%J.e sh $LOG_dir/$sample.map.sh\n";
		#$SAM_sys.="bsub -q VIP_p -o $LOG_OUT_dir/$sample.%J.o -e $LOG_OUT_dir/$sample.%J.e sh $LOG_dir/$sample.map.sh\n";

		$SAM_sys.="sh $LOG_dir/$sample.map.sh\n";

		#$SAM_sys.="bowtie2 -p 4 -x $Index2 -1 $fq1 -2 $fq2 |samtools view -bS -o $BAM_dir/$sample.bam\n";
		#$BAMpost_sys0.="samtools view -bS $SAM_dir/$sample.sam -o $BAM_dir/$sample.bam\n";

		$BAMpost_sys2.="samtools sort -n $BAM_dir/$sample.bam -o $BAMSort_dir/$sample.sortN.bam\n";
		$BAMpost_sys2.="samtools sort $BAM_dir/$sample.bam -o $BAMSort_dir/$sample.sort.bam ";
		$BAMpost_sys2.=" && samtools index $BAMSort_dir/$sample.sort.bam\n";
		
		$BAMpost_sys1.="perl $Bin/bin/Mapped_regoin_stat_wlp.pl $GTF $BAM_dir/$sample.bam $MapGene_dir/$sample.map.txt\n";
		$BAMpost_sys1.="bam_stat.py  -i  $BAM_dir/$sample.bam > $BamStat_dir/$sample.bamstat\n";
		
		push @SNP_bams, "$BAMSort_dir/$sample.sort.bam";
		$BAMQC_sys.="geneBody_coverage.py -r $GTFBed -i $BAMSort_dir/$sample.sort.bam -o $MapQC_dir/$sample\n";
		$BAMQC_sys.="read_distribution.py -r $GTFBed -i $BAMSort_dir/$sample.sort.bam > $MapQC_dir/$sample.read_distribution && Rscript $Bin/bin/ReadDistribution_ggplot2.r $MapQC_dir/$sample.read_distribution\n";
		$BAMQC_sys.="RPKM_saturation.py -r $GTFBed -d '1+-,1-+,2++,2--' -i $BAMSort_dir/$sample.sort.bam  -o $MapQC_dir/$sample\n";

		my $strand_tmp=$species_strand;
		$strand_tmp="reverse" if($species_strand eq "yes");
		$MapExp_sys.="htseq-count -f bam -r name -m intersection-strict $BAMSort_dir/$sample.sortN.bam $GTF -s $strand_tmp > $MapExp_dir/$sample.rpkm\n";

		open SH_TMP,">$LOG_dir/$sample.map.sh";
		print SH_TMP "bowtie2 -p 16 -x $Index2 -1 $fq1 -2 $fq2 |samtools view -bS -o $BAM_dir/$sample.bam\n";

		print SH_TMP "bam_stat.py  -i  $BAM_dir/$sample.bam > $BamStat_dir/$sample.bamstat\n";
		print SH_TMP "perl $Bin/bin/Mapped_regoin_stat_wlp.pl $GTF $BAM_dir/$sample.bam $MapGene_dir/$sample.map.txt\n";
		
		print SH_TMP "samtools sort -n $BAM_dir/$sample.bam -o $BAMSort_dir/$sample.sortN.bam && htseq-count -f bam -s $strand_tmp -r name -m intersection-strict  $BAMSort_dir/$sample.sortN.bam $GTF > $MapExp_dir/$sample.rpkm\n";

		print SH_TMP "samtools sort $BAM_dir/$sample.bam -o $BAMSort_dir/$sample.sort.bam && samtools index $BAMSort_dir/$sample.sort.bam\n";
		print SH_TMP "geneBody_coverage.py -r $GTFBed -i $BAMSort_dir/$sample.sort.bam -o $MapQC_dir/$sample \n";
		print SH_TMP "read_distribution.py -r $GTFBed -i $BAMSort_dir/$sample.sort.bam > $MapQC_dir/$sample.read_distribution && Rscript $Bin/bin/ReadDistribution_ggplot2.r $MapQC_dir/$sample.read_distribution\n";
		my $strand_RPKM="";
		$strand_RPKM="-d '1+-,1-+,2++,2--'" if($species_strand eq "yes");
		print SH_TMP "RPKM_saturation.py -r $GTFBed -i $BAMSort_dir/$sample.sort.bam  -o $MapQC_dir/$sample  && sed 's/pdf/png/g' $MapQC_dir/${sample}.geneBodyCoverage.r > $MapQC_dir/${sample}.geneBodyCoverage.png.r  &&  Rscript $MapQC_dir/${sample}.geneBodyCoverage.png.r\n";
		print SH_TMP "sed 's/pdf/png/g' $MapQC_dir/${sample}.saturation.r > $MapQC_dir/${sample}.saturation.png.r && Rscript $MapQC_dir/${sample}.saturation.png.r\n";
		close SH_TMP;
		
		#my $BAMpost_sys.="inner_distance.py -r $GTFBed -i $BAM_dir/$sample.bam -o $sample\n";
		#my $BAMpost_sys.="read_duplication.py -i $BAM_dir/$sample.bam -o $sample\n";
	}
	close F;
	open SH1,">$SH_dir/01_Map.sh";
	print SH1 $SAM_sys;
	close SH1;
	
	#open SH1,">$SH_dir/02_1_Mappost.sh";
	#print SH1 $BAMpost_sys0;
	#close SH1;

	#open SH1,">$SH_dir/02_1_Mappost.sh";
	#print SH1 $BAMpost_sys1;
	#close SH1;
	
	#open SH1,">$SH_dir/02_2_Mappost.sh";
	#print SH1 $BAMpost_sys2;
	#close SH1;

	#open SH1,">$SH_dir/03_1_MapQC.sh";
	#print SH1 $BAMQC_sys;
	#close SH1;

	#open SH1,">$SH_dir/03_2_MapExp.sh";
	#print SH1 $MapExp_sys;
	#close SH1;

	my $SNP_bams=join(" ",@SNP_bams);

	my $SNP_sys="samtools mpileup -f $Genome $SNP_bams  | java -jar $Bin/bin/VarScan.v2.3.7.jar mpileup2cns  --p-value 0.01 --min-avg-qual 20 --variants --output-vcf --vcf-sample-list $Sample_list > $SNP_dir/variant.vcf && perl $Bin/bin/Vcf_stat.pl -i $SNP_dir/variant.vcf -gtf $GTF -o $SNP_dir/result\n\nperl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $SNP_dir/result/result.stat.txt -o $SNP_dir/result/result.stat.xlsx\n\n";
	#my $SNP_sys="samtools mpileup -f $Genome $SNP_bams  | java -jar $Bin/bin/VarScan.v2.3.7.jar mpileup2cns  --p-value 0.01 --min-avg-qual 20 --variants --output-vcf --vcf-sample-list $Sample_list > $SNP_dir/variant.vcf\n\n";
	#$SNP_sys.="perl $SCRIPT_PATH->{'Structure-run_annovar'} -annoDB $annoDB -gtf $GTF -vcf $SNP_dir/variant.vcf -o $SNP_dir/result";

	open SH1,">$LOG_dir/SNP.sh";
	print SH1 $SNP_sys;
	close SH1;

	my @RP_L;
	my @RP_bam;
	my %RP_bam;
	foreach my $group (keys %bam) {
		push @RP_L,$group;
		push @RP_bam,(join(",",(keys %{$bam{$group}})));
	}
	my $RP_bam=join(" ",@RP_bam);
	my $RP_L=join(",",@RP_L);

	#my $sys_RP="\nmkdir $RP_dir/Novo_transcript\ncd $RP_dir/Novo_transcript\n";
	#$sys_RP="awk 'BEGIN{FS=\"\\t\";chr=\"chr\"}FNR>1{if(\$8~/anti/){b++;if(\$5==\"+\"){begin=\$1;termin=\$4;}else{begin=\$4;termin=\$1}printf \"%s\\t%s\\t%s\\tAnti_%04d|%s\\t0\\t%s\\n\",chr,begin,termin,b,\$8,\$5 > \"anti_transcript.bed\" }else if(\$5!=\"?\"){c++;if(\$5==\"+\"){start=\$1;end=\$4;}else{start=\$4;end=\$1}printf \"%s\\t%s\\t%s\\tNovo_%04d\\t0\\t%s\\n\",chr,start,end,c,\$5 > \"novo_transcript.bed\" }else{e++;printf \"%s\\t%s\\t%s\\tUNovo_%04d\\t0\\t%s\\n\",chr,\$1,\$4,e,\"+\" > \"undetermind_transcript.bed\"}}'  $RP_dir/*_transcripts.txt \n";
	

	#$sys_RP.="cut -f 1,4,5,7,8 $RP_dir/*_transcripts.txt|grep \"^[0-9]\"|cat $Bin/bin/TTS_head - |sed 's/\\t\\t/\\t-\\t/g'> $RP_dir/TSS_TTS.txt\n";
	#$sys_RP.="mkdir $RP_dir/UTR\ncd $RP_dir/UTR\nawk \'BEGIN{FS=OFS=\"\\t\";chr=\"$chr\"}FNR>1{if(\$1!=\"\"&&\$2!=\"\"){if(\$5==\"+\"&&\$1!=\$2){print chr,\$1,\$2,\"5_UTR|\"\$7\"|\"\$6,\"0\",\$5}if(\$5==\"-\"&&\$1!=\$2){print chr,\$2,\$1,\"3_UTR|\"\$7\"|\"\$6,\"0\",\$5}}if(\$3!=\"\"&&\$4!=\"\"){if(\$5==\"+\"&&\$3!=\$4){print chr,\$3,\$4,\"3_UTR|\"\$7\"|\"\$6,\"0\",\$5}if(\$5==\"-\"&&\$1!=\$2){print chr,\$4,\$3,\"5_UTR|\"\$7\"|\"\$6,\"0\",\$5}}}'  $RP_dir/*_transcripts.txt  > UTR.bed\ngrep 5_UTR UTR.bed > 5.bed\ngrep 3_UTR UTR.bed > 3.bed\n";
	#$sys_RP.="bedtools getfasta -fi $RockhopperDir/*.fna -bed 5.bed -fo 5_UTR.fa -name -s\n";
	#$sys_RP.="bedtools getfasta -fi $RockhopperDir/*.fna -bed 3.bed -fo 3_UTR.fa -name -s\n";
	my $sys_RP="perl $Bin/bin/post_RP.pl $gi $RP_dir $RockhopperDir $Genome $ProgramDirectory/05_DESeq/Heatmap/list/list \n";
	#&& cp $RP_dir/To_194_sRNA_mRNA_target.sh $ProgramDirectory/SH\n";

	$sys_RP.="\n";

	open SH,">$LOG_dir/Rockhopper.sh";
	my $strand_tmp="true" if($species_strand eq "yes");
	$strand_tmp="false" if($species_strand eq "no");
	print SH "java -Xmx10g -cp $Bin/bin/Rockhopper.jar Rockhopper -s $strand_tmp -g $RockhopperDir -L $RP_L -v TRUE -o $RP_dir $RP_bam\n";
	print SH $sys_RP;
	close SH;

	# $SAM_sys.="bsub -M 50 -R \"affinity[thread(4)]\" -q psnpublic -J $Project_ID.map_htseq -o $LOG_OUT_dir/$sample.%J.o -e $LOG_OUT_dir/$sample.%J.e \"hostname&&sh $LOG_dir/$sample.map.sh&&touch $LOG_OUT_dir/$sample.%J.finish\"\n\n";

	my $RP_bsub="sh $LOG_dir/Rockhopper.sh\n";

	$RP_bsub.="sh $LOG_dir/SNP.sh\n";

	$RP_bsub.="sh $LOG_dir/05_Exp.sh\n";

	#my $RP_bsub="bsub -q psnpublic -o $LOG_OUT_dir/Rockhopper.%J.o -e $LOG_OUT_dir/Rockhopper.%J.e sh $LOG_dir/Rockhopper.sh\n";
	#$RP_bsub.="bsub -q psnpublic -o $LOG_OUT_dir/SNP.%J.o -e $LOG_OUT_dir/SNP.%J.e sh $LOG_dir/SNP.sh\n";
	#$RP_bsub.="bsub -q psnpublic -o $LOG_OUT_dir/05_Exp.%J.o -e $LOG_OUT_dir/05_Exp.%J.e sh $LOG_dir/05_Exp.sh\n";

	open SH1,">$SH_dir/02_exp_snp_Rockhopper.sh";
	print SH1 $RP_bsub ;
	close SH1;

	open SH1,">$SH_dir/$Project_ID.Prokaryote.main.sh";
	print SH1 "#!/bin/bash\nQuick_Sbatch.pl -i $SH_dir/01_Map.sh -o $LOG_OUT_dir -J $Project_ID.map_htseq-count  -n 4 -m 40GB\n ";
	print SH1 "Quick_Sbatch.pl -i $SH_dir/02_exp_snp_Rockhopper.sh -o $LOG_OUT_dir -J $Project_ID.exp_snp_Rockhopper  -n 6 -m 20GB\n";
	print SH1 "sh $RP_dir/run_tmp1.sh\nsh $RP_dir/run_tmp2.sh\nsh $RP_dir/run_tmp3.sh\n";
	close SH1;
	
}

sub Group_File{
        my @sample=@{$_[0]};
        my @groups=@{$_[1]};
        my $out=$_[2];

        open R,">$out";
        for my $i(0..(scalar(@sample)-1)){
                print R "$groups[$i]\t$sample[$i]\n";
        }
        close R;
}

sub Sample_Group{
        my @sample=@{$_[0]};
        my $ProgramDirectory=$_[1];
        open R,">$ProgramDirectory/design/sample_group";
		open R2,">$ProgramDirectory/design/Clean_Map_File";
		open R3,">$ProgramDirectory/design/Sample_list";
		open R4,">$ProgramDirectory/design/RPKM.txt";
        for my $sample(@sample){
            print R "$sample	$sample\n";
			print R2 "$sample	$ProgramDirectory/02_Filter/Clean_cutData//$sample.summary	$ProgramDirectory/03_Map/BamStat/$sample.bamstat	$ProgramDirectory/03_Map/MapGene/$sample.map.txt\n";
			print R3 "$sample\n";
			print R4 "$sample	$ProgramDirectory/03_Map/MapExp/$sample.rpkm\n";
        }
        close R;
		close R2;
		close R3;
		close R4;
}

sub DESeqFile{
        my @Ctrl=@{$_[0]};
        my @Case=@{$_[1]};
        die ("[ERROR] Ctrl number is not equal to Case Number, Please chech config file\n\n") if (@Ctrl ne @Case);
        my $group_file=$_[2];
        my $ProgramDirectory=$_[3];
		my $deseq_file="$ProgramDirectory/design/DESeq_file";
        my %vs;
        open R,">$deseq_file";
        for my $i (0..(scalar(@Ctrl)-1)){
                my $vs=$Ctrl[$i]."_vs_".$Case[$i];
                print R "$vs    $ProgramDirectory/05_DESeq/DESeq/ReadCount.$vs.DESeq.DE_results\n";
                $vs{$vs}=1;
        }
        close R;

        foreach my $vs(keys %vs){
                my @g=split("_vs_",$vs);
                open R,">$design_dir/$vs.sample";
                open S,"$group_file";
                while(<S>){
                        next unless(/\S/);
                        chomp;
                        my @d=split(/\t/,$_);
                        if($d[0] eq $g[0]){print R $_."\n"}
                        elsif($d[0] eq $g[1]){print R $_."\n"}
                        else{next};
                }
                close S;
                close R;
        }
}

sub Expression{
	my $ProgramDirectory=$_[0];
	my $Annotation=$_[1];
	my $protein_list=$_[2];
	my $Project_ID=$_[3];
	
	&OutDir("$ProgramDirectory/04_Expression/Picture");
	&OutDir("$ProgramDirectory/05_DESeq/V_MA");
	&OutDir("$ProgramDirectory/05_DESeq/PPI");
	&OutDir("$ProgramDirectory/05_DESeq/Heatmap");
	&OutDir("$ProgramDirectory/05_DESeq/Heatmap/list");
	my $sys.="perl $Bin/bin/Merge_Rpkm.pl $protein_list $ProgramDirectory/design/RPKM.txt $ProgramDirectory/04_Expression/ReadCount\n\n";
	$sys.="perl $Bin/bin/Count_rpkm_exon_length.pl -i $ProgramDirectory/04_Expression/ReadCount -o $ProgramDirectory/04_Expression/ -f $Annotation && perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Annotation/add_Annotation/add_Annotation.pl -i $ProgramDirectory/04_Expression//Expression.xls -a $Annotation -o $ProgramDirectory/04_Expression//Expression_with_annotation.xls  && perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/04_Expression//Expression_with_annotation.xls -o $ProgramDirectory/04_Expression/Expression.xlsx\n\n";

	my $sys_this="perl $perl_SUB_expression -E $ProgramDirectory/04_Expression/RPKM.xls -O $ProgramDirectory/04_Expression/Picture -C $ProgramDirectory/04_Expression/ReadCount -T FPKM -G $ProgramDirectory/design/group.txt -P $Project_ID -IP YZ2\n\n";
	system($sys_this);
	$sys.="sh $ProgramDirectory/04_Expression/Picture/SH/$Project_ID.tmp_expressionPicture.sh\n\n";
	$sys.="for i in \`ls $ProgramDirectory/04_Expression/Picture/*.txt|sed 's/.txt//'|xargs\`;do perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i \${i}.txt -o \${i}.xlsx;done\n\n";
	$sys.="perl $perl_SUB_DESeq -OD $ProgramDirectory/05_DESeq -CT $ProgramDirectory/design/contrast.txt -RC $ProgramDirectory/04_Expression/ReadCount -VENN $VENN -EXP $ProgramDirectory/04_Expression/RPKM.xls -FG $ProgramDirectory/design/group.txt -P $Project_ID -IP YZ2\n\n";
	#system($sys_this);

	$sys.="sh $ProgramDirectory/05_DESeq/SH/$Project_ID.DESeqProcess.sh\n\n";
	$sys.="for i in \`ls -d $ProgramDirectory/05_DESeq/Heatmap/*.heatmap.txt|awk -F\"/\" '{print \$NF}'|cut -f1 -d\".\"|xargs\`;do perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib//Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/Heatmap/\${i}.heatmap.txt -o $ProgramDirectory/05_DESeq/Heatmap/\${i}.heatmap.xlsx;done\n\n";
	$sys.="perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib//Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/Heatmap/ALL_cluster.txt -o $ProgramDirectory/05_DESeq/Heatmap/ALL_cluster.xlsx\n\n";
	$sys.="total_readcount_file=\`ls -d $ProgramDirectory/05_DESeq/DESeq/ReadCount.*|xargs\`\n perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/DE/DEG_stat/DEG_stat.pl -o  $ProgramDirectory/05_DESeq/ -log2FC 1 -Pval 0.05 \$total_readcount_file\n\n";
	$sys.="cp $ProgramDirectory/05_DESeq/DESeq_Results/DEG_stat.* $ProgramDirectory/05_DESeq/DESeq/  && perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/DESeq/DEG_stat.txt -o $ProgramDirectory/05_DESeq/DESeq/DEG_stat.xlsx\n\n";
	$sys.="for i in \`ls $ProgramDirectory/05_DESeq/DESeq/ReadCount.*|awk -F\"/\" '{print \$NF}'|cut -f2 -d\".\"|xargs\`;do perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Annotation/add_Annotation/add_Annotation.pl -i $ProgramDirectory/05_DESeq/DESeq/ReadCount.\${i}.DESeq.DE_results -a $Annotation -o $ProgramDirectory/05_DESeq/DESeq/\${i}.DESeq.xls;perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Annotation/add_Annotation/add_Annotation.pl -i $ProgramDirectory/05_DESeq/DESeq_Results/ReadCount.\${i}.DESeq.DE_results.Down -a  $Annotation -o $ProgramDirectory/05_DESeq/DESeq/\${i}.DESeq.Down.xls;perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Annotation/add_Annotation/add_Annotation.pl -i $ProgramDirectory/05_DESeq/DESeq_Results/ReadCount.\${i}.DESeq.DE_results.Up -a  $Annotation -o $ProgramDirectory/05_DESeq/DESeq/\${i}.DESeq.Up.xls;perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/DESeq/\${i}.DESeq.xls -o $ProgramDirectory/05_DESeq/DESeq/\${i}.DESeq.xlsx -deseq;perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/DESeq/\${i}.DESeq.Up.xls -o $ProgramDirectory/05_DESeq/DESeq/\${i}.DESeq.Up.xlsx;perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/DESeq/\${i}.DESeq.Down.xls -o  $ProgramDirectory/05_DESeq/DESeq/\${i}.DESeq.Down.xlsx;done\n\n";
	$sys.="DESeq_file=\`ls -d $ProgramDirectory/05_DESeq/DESeq/*.DESeq.xls|xargs \` && perl $SCRIPT_PATH->{'Interaction-degPPI'} -pair $PPI -log2fc 1 -pval 0.05 -score 0.95 -mode both -o $ProgramDirectory/05_DESeq/PPI \${DESeq_file} \n\n";
	my %DEG_files;
	open F,"$ProgramDirectory/design/contrast.txt";
	while (<F>) {
		next if(/^\#/);
		next unless(/\S/);
		chomp;
		my ($c,$v)=split("\t",$_);
		$DEG_files{"$ProgramDirectory/05_DESeq/DESeq/ReadCount.$c\_vs_$v.DESeq.DE_results"}=1;
		$sys.="perl $SCRIPT_PATH->{'Enrichment-Gene_enrichment'} -org prokaryotes -o $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v -Annotation $Annotation -up $ProgramDirectory/05_DESeq/tmp_DESeq/$c\_vs_$v.UP.list -down $ProgramDirectory/05_DESeq/tmp_DESeq/$c\_vs_$v.DOWN.list && /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v/GO_enrichment.xls -o $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v/GO_enrichment.xlsx && /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v/KEGG_enrichment.xls -o $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v/KEGG_enrichment.xlsx \n";
		$sys.="perl $SCRIPT_PATH->{'Enrichment-Gene_enrichment'} -org prokaryotes -o $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v.UP -Annotation $Annotation -l $ProgramDirectory/05_DESeq/tmp_DESeq/$c\_vs_$v.UP.list  && /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v.UP/GO_enrichment.xls -o $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v.UP/GO_enrichment.xlsx && /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v.UP/KEGG_enrichment.xls -o $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v.UP/KEGG_enrichment.xlsx \n";
		$sys.="perl $SCRIPT_PATH->{'Enrichment-Gene_enrichment'} -org prokaryotes -o $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v.DOWN -Annotation $Annotation  -l $ProgramDirectory/05_DESeq/tmp_DESeq/$c\_vs_$v.DOWN.list && /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v.DOWN/GO_enrichment.xls -o $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v.DOWN/GO_enrichment.xlsx && /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v.DOWN/KEGG_enrichment.xls -o $ProgramDirectory/05_DESeq/Enrichment/$c\_vs_$v.DOWN/KEGG_enrichment.xlsx \n";
	}
	close F;
	my $DEG_files=join(" ",(keys %DEG_files));

	
	
	$sys.="perl $SCRIPT_PATH->{'DE-genome_circlize'} -c $cytoBand -g $GTF2 -chr_list $Chromosome -o $ProgramDirectory/05_DESeq/DESeq/ $DEG_files\n\n";
	$sys.="perl $Bin/bin/Clean_Map_data_self.pl -i $Clean_Map_File -O $map_dir/Summary\n\n";
	open SH1,">$ProgramDirectory/SH/LOG/05_Exp.sh";
	print SH1 $sys;
	close SH1;
}


sub Expression2{
	my $ProgramDirectory=$_[0];
	my $Annotation=$_[1];
	my $protein_list=$_[2];
	&OutDir("$ProgramDirectory/04_Expression/Picture");
	&OutDir("$ProgramDirectory/05_DESeq/V_MA");
	&OutDir("$ProgramDirectory/05_DESeq/PPI");
	&OutDir("$ProgramDirectory/05_DESeq/Heatmap");
	&OutDir("$ProgramDirectory/05_DESeq/Heatmap/list");
	my $sys.="perl $Bin/bin/Merge_Rpkm.pl $protein_list $ProgramDirectory/design/RPKM.txt $ProgramDirectory/04_Expression/ReadCount\n";
	$sys.="perl $Bin/bin/Count_rpkm_exon_length.pl -i $ProgramDirectory/04_Expression/ReadCount -o $ProgramDirectory/04_Expression/ -f $Annotation\n\n";

	$sys.="Rscript $Bin/bin/cor_pearson.r $ProgramDirectory/04_Expression/RPKM.xls $ProgramDirectory/04_Expression/Picture/mRNA\n";
    $sys.="Rscript $Bin/bin/PCA.r $ProgramDirectory/04_Expression/ReadCount $ProgramDirectory/design/group.txt $ProgramDirectory/04_Expression/Picture\n";
    $sys.="Rscript $Bin/bin/RPKM.density.R $ProgramDirectory/04_Expression/RPKM.xls $ProgramDirectory/04_Expression/Picture/mRNA\n";
    $sys.="Rscript $Bin/bin/boxplot.RPKM.R $ProgramDirectory/04_Expression/RPKM.xls $ProgramDirectory/04_Expression/Picture/mRNA 0\n";


	$sys.="\nperl $Bin/bin/DESeq_split.pl $ProgramDirectory/04_Expression/ReadCount $ProgramDirectory/design/group.txt $ProgramDirectory/design/contrast.txt $ProgramDirectory/05_DESeq/\n";
	#$sys.="run_DE_analysis.pl --matrix $ProgramDirectory/04_Expression/ReadCount --method DESeq --samples_file $ProgramDirectory/design/group.txt --min_rowSum_counts 0 --contrasts $ProgramDirectory/design/contrast.txt --output $ProgramDirectory/04_Expression/DESeq\n";
	$sys.="Rscript $Bin/bin/V_MA.R $ProgramDirectory/design/DESeq_file $ProgramDirectory/05_DESeq/V_MA\n";
	$sys.="perl $Bin/bin/DEG_count.pl $ProgramDirectory/05_DESeq/DESeq ReadCount $ProgramDirectory/05_DESeq/Heatmap\n";

	my $list_sh="\n";
	my $list_all;
	my @list_venn;
	open F,"$ProgramDirectory/design/contrast.txt";
	while (<F>){
		chomp;
		next unless(/\S/);
		my $vs=$_;
		$vs=~s/\t/_vs_/g;
		push @list_venn,$vs;
		$list_all.=" $ProgramDirectory/05_DESeq/Heatmap/list/$vs";
		$list_sh.="cut -f 1 $ProgramDirectory/05_DESeq/Heatmap/$vs.UP.xls $ProgramDirectory/05_DESeq/Heatmap/$vs.DOWN.xls |grep -v \"^id\$\" | sort |uniq > $ProgramDirectory/05_DESeq/Heatmap/list/$vs\n";
		$list_sh.="cd $ProgramDirectory/05_DESeq/Heatmap/ && Rscript $Bin/bin/heatmap.R $ProgramDirectory/05_DESeq/Heatmap/list/$vs $ProgramDirectory/04_Expression/RPKM.xls $design_dir/$vs.sample $vs\n";
	}
	$list_sh.="cat $list_all |sort|uniq > $ProgramDirectory/05_DESeq/Heatmap/list/list\n";
	$list_sh.="cd $ProgramDirectory/05_DESeq/Heatmap/ && Rscript $Bin/bin/heatmap.R $ProgramDirectory/05_DESeq/Heatmap/list/list $ProgramDirectory/04_Expression/RPKM.xls $design_dir/group.txt all\n";

	$sys.=$list_sh;

	my $list_venn=join(" ",@list_venn);
	if((@list_venn>1)and(@list_venn<6)){$sys.="cd $ProgramDirectory/05_DESeq/Heatmap/list/ && Rscript $Bin/bin/venn_list.R $list_venn\n"};
	if(@list_venn>1){$sys.="cd $ProgramDirectory/05_DESeq/Heatmap/list/ && Rscript $Bin/bin/count_inter_DEGs_list.R $list_venn\n"};

	close F;


	$sys.="\nperl /Business/psn_company/t01/public/noref_pipline/New_pipeline/DEG/Pass_DESeq_result.pl -input $ProgramDirectory/05_DESeq/DESeq -out_dir $ProgramDirectory/05_DESeq/Enrichment -annotation $Annotation\n\n";
	

	open SH1,">$ProgramDirectory/SH/LOG/05_Exp.sh";
	print SH1 $sys;
	close SH1;
}

sub Contrast_File{
        my @Ctrl=@{$_[0]};
        my @Case=@{$_[1]};
        die ("[ERROR] Ctrl number is not equal to Case Number, Please chech config file\n\n") if (@Ctrl ne @Case);
        my $contrast_file=$_[2];

        open R,">$contrast_file";
        for my $i (0..(scalar(@Ctrl)-1)){
	    print R "$Ctrl[$i]\t$Case[$i]\n";
        }
        close R;
		
}

sub Config{
        my $config_file=$_[0];
        my %config;
        open F,$config_file;
        while (<F>){
                next if(/^\$\$/);
		next if(/^#/);
                next unless(/\S/);
                s/^\s*//g;
                s/\s*$//g;
                s/\s*=\s*/=/g;
                my @d=split(/\=/,$_);
                my @group=split(/\s+/,$d[1]);
                $config{$d[0]}=\@group;
        }
        close F;
        return(\%config);
}

sub OutDir{
        my $out_dir=$_[0];
        my $sys;
        if(-e $out_dir){
        #       $sys="rm -r $out_dir";
        }
        $sys.="\n mkdir $out_dir";
        unless(-e $out_dir){system(`$sys`)};
}

