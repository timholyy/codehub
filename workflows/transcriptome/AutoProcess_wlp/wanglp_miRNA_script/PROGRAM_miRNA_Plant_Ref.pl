#!/usr/bin/perl -w
use strict;
use FindBin qw($Bin $Script);

my $usage=<<"USAGE";
Usage:
        $0 <config>
          <config>: i.e. $Bin/plant_config.txt

USAGE

my ($SH_enrichment_dir,$SH_sRNA_dir,$SH_wlp_sRNA_dir,$SH_sRNA_flow_dir,$db_Rfam_dir,$db_miRBase22_dir);
{
	$SH_enrichment_dir="/Business/psn_company/Work/Transcriptome/T01/bin/Trans_ref/Enrichment";


	$SH_sRNA_dir="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/wanglp_miRNA_script/sRNA/smallRNA";
	$SH_wlp_sRNA_dir="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/wanglp_miRNA_script/sRNA/small_wlp";
	$SH_sRNA_flow_dir="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/wanglp_miRNA_script/sRNA/sRNA_workflow";

	$db_Rfam_dir="/PERSONALBIO/work/transcriptome/Datum/Database/Rfam13";
	$db_miRBase22_dir="/PERSONALBIO/work/transcriptome/Datum/Database/miRBase22";
}

if(@ARGV==0){die $usage};
my %config=%{&config($ARGV[0])};


my $Data=$config{"Data"}[0];
my $Contrast=$config{"contrast"}[0];
my $ProgramDirectory=$config{"ProgramDirectory"}[0];
my $ProgramID=$config{"ProgramID"}[0];
my $mature=$config{"Mature"}[0];
my $family=$config{"Family"}[0];
my $index=$config{"NoSpaceGenome"}[0];
my $short=$config{"Short"}[0];
my $adaptor=$config{"Adaptor"}[0];
my $gene_mRNA=$config{"gene_mRNA"}[0];
my $Annotation=$config{"Annotation"}[0];

my ($UTR,$gene, $UTR_gene)=(".",".");

if(exists $config{"UTR"}){
	$UTR=$config{"UTR"}[0];
	$UTR_gene=$UTR;
}elsif(exists $config{"gene"}){
	$gene=$config{"gene"}[0];
	$UTR_gene=$gene;
}
my $Kind=$config{"Kind"}[0];
my $db_for_conservation="$db_miRBase22_dir/Metazoa/Metazoa_mature.fa" if($Kind eq "Animal");
$db_for_conservation="$db_miRBase22_dir/Viridiplantae/Viridiplantae_mature.fa" if($Kind eq "Plant");
 
#===============================================
# 0. generate relative design file
#===============================================
my $design_dir="$ProgramDirectory/design";
my $group_file="$design_dir/group.txt";
my $DESeq_file="$ProgramDirectory/design/DESeq_file";

&OutDir($design_dir);
my %unigene=%{&Design($ProgramDirectory,$Data,$Contrast)};

my $LOG_dir="$ProgramDirectory/LOG";
&OutDir($LOG_dir);

my $SH_dir="$ProgramDirectory/SH";
&OutDir($SH_dir);

##===================================================
## 1. Get Cleandata
##===================================================
my $Cleandata_dir="$ProgramDirectory/02_Cleandata";
my $Cleandata_tmp_dir="$LOG_dir/02_Cleandata_tmp";
&OutDir($Cleandata_dir);
&OutDir($Cleandata_tmp_dir);

{
	
	open R,">$SH_dir/$ProgramID.01_Clean.sh";
	print R "# Clean raw data \n";
	$adaptor =~ /TGGAATTCTCGGGTGCCAAGG/ ? print R "rm -r $Cleandata_dir && sh /PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/sRNA_tools/biookit_miRNAfilter.sh -m 18 -M 36  -a TGGAATTCTCGGGTGCCAAGG -c $design_dir/config -o $Cleandata_dir \n" : print R "rm -r $Cleandata_dir && python /PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/sRNA_tools/miRNASeqFilter.py -c $design_dir/config -a $adaptor -o $Cleandata_dir \n\n";#> $LOG_dir/$ProgramID.01_Clean.log\n\n";
	print R "# Get rid of nonsense files \n";
	print R "mv $Cleandata_dir/*_adapter_unmatch.fq $Cleandata_dir/*_low_quality.fq $Cleandata_dir/*_trimed.fq $Cleandata_tmp_dir\ngunzip $Cleandata_dir/*.fq.gz\n";
	close R;
}

##===================================================
## 2. Get SmallRNA Seq
##===================================================
my $smallRNASeq_dir="$ProgramDirectory/03_smallRNASeq";
&OutDir($smallRNASeq_dir);
{
	my $sys="# Group read plates into batches\n";
	$sys.="mapper_196.pl $design_dir/config_mirdeep -d -e -h -m -s $smallRNASeq_dir/reads_collapsed.fa -v -n > $LOG_dir/$ProgramID.02_smallRNASeq.log\n\n";
	
	$sys.="# split uniq reads \n";
	$sys.="perl $SH_sRNA_dir/sRNA_split_unique_reads.pl $design_dir/config $smallRNASeq_dir/reads_collapsed.fa $smallRNASeq_dir \n\n";

	$sys.="# preprocess sequence for venn \n";
	$sys.="perl $SH_wlp_sRNA_dir/sRNA_venn_pre_wlp.pl $smallRNASeq_dir $design_dir/config all\n\n";

	$sys.="# plot venn figure \n";
	my @unigene_group=(sort(keys %unigene));
	if(@unigene_group<6){
		 $sys.="sh $smallRNASeq_dir/venn_plot.sh\n\n";
	}else{
		print "\n[Warning] Group more than 5, U can split $design_dir/config and re-run $SH_sRNA_dir/sRNA_split_unique_reads.pl, and get splitted venn plot\n\n";
	 }

	open R,">$SH_dir/$ProgramID.02_smallRNASeq.sh";
	print R $sys;
	close R;
}

##===================================================
## 3. Rfam
##===================================================
my $Rfam_dir="$ProgramDirectory/04_Rfam";
&OutDir($Rfam_dir);
&OutDir("$Rfam_dir/split_reads_collapsed");
{
	open R,">$SH_dir/$ProgramID.03_Rfam.sh";
	print R "# blast to Rfam\n";
	print R "/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib//Tools/split_fa/split_fa.pl -i $smallRNASeq_dir/reads_collapsed.fa -o $Rfam_dir/split_reads_collapsed -n 50 \n";
	print R "for i in {0..49};do echo -e blastn -query $Rfam_dir/split_reads_collapsed/\$\{i\}.fa -db $db_Rfam_dir/Rfam.fasta -word_size 7 -outfmt \\\'6 qseqid sseqid nident qlen length mismatch gapopen qstart qend sstart send evalue bitscore\\\' -max_target_seqs 1 -num_threads 16 -out $Rfam_dir/split_reads_collapsed/blast_rfam_\$\{i\} >>$Rfam_dir/split_reads_collapsed/blastn.sh ;done \n";
	print R "Quick_Sbatch.pl -i $Rfam_dir/split_reads_collapsed/blastn.sh -o $Rfam_dir/split_reads_collapsed/LOG   -n 4  \n";
	print R "cat $Rfam_dir/split_reads_collapsed/blast_rfam_* > $Rfam_dir/blast_rfam  \n";
	#print R "blastn -query $smallRNASeq_dir/reads_collapsed.fa -db $db_Rfam_dir/Rfam.fasta -word_size 7 -outfmt '6 qseqid sseqid nident qlen length mismatch gapopen qstart qend sstart send evalue bitscore' -max_target_seqs 1 -num_threads 16 -out $Rfam_dir/blast_rfam > $LOG_dir/$ProgramID.03_Rfam.log\n\n";

	print R "# get ncRNA annotation based on blast results, mismatch<2\n";
	print R "perl $SH_sRNA_dir/sRNA_filter_blast_rfam.pl $Rfam_dir/blast_rfam $db_Rfam_dir/Rfam_id_type  $Rfam_dir/Rfam.txt >> $LOG_dir/$ProgramID.03_Rfam.log\n\n";
	
	print R "# summary ncRNA annotation\n";
	print R "Rscript $SH_sRNA_dir/sRNA_summary_rfam.R $design_dir/config $Rfam_dir/Rfam.txt $Rfam_dir >> $LOG_dir/$ProgramID.03_Rfam.log\n\n";

	print R "# get reads ID annotated to Rfam(ncRNA)\n";
	print R "cut -f 1 $Rfam_dir/Rfam.txt |sort|uniq >> $Rfam_dir/ex_id\n\n";

	print R "# get seq unmapped to Rfam \n";
	print R "perl $SH_sRNA_dir/sRNA_exclude_seqs_according_id.pl $smallRNASeq_dir/reads_collapsed.fa $Rfam_dir/ex_id $Rfam_dir/reads_no_rfam.fa 1> $Rfam_dir/exclude.fa 2>> $LOG_dir/$ProgramID.03_Rfam.log\n\n";
#	print R "gzip $Rfam_dir/Rfam.txt\n\n";
	close R;
}


##===================================================
## 4. miRBase
##===================================================
my $miRBase_dir="$ProgramDirectory/05_miRBase";
&OutDir($miRBase_dir);
{
	open R,">$SH_dir/$ProgramID.04_miRBase.sh";
	unless (-e "$mature.nhr") {
		print R "# makeblastdb for miRBase: $mature\n";
		print R "makeblastdb -in $mature -dbtype nucl -title $mature -parse_seqids -out $mature -logfile File_Name\n\n";
	}

	print R "# blast to miRbase: $mature\n";
	print R "blastn -query $Rfam_dir/reads_no_rfam.fa -db $mature -word_size 7 -strand plus -outfmt '6 qseqid sseqid nident qlen length mismatch gapopen qstart qend sstart send evalue bitscore' -max_target_seqs 1 -num_threads 10 -out $miRBase_dir/blast_mirbase > $LOG_dir/$ProgramID.04_miRBase.log\n\n";

	#mismatch<2
	print R "# get reads mapped to miRBase, mismatch < 2\n";
	print R "perl $SH_sRNA_dir/sRNA_filter_blast_miRBase.pl $miRBase_dir/blast_mirbase $miRBase_dir/miRNA.txt 2 >> $LOG_dir/$ProgramID.04_miRBase.log\n\n";

	print R "# get miRNA expression, out: miRNA.summary,expression_tmp,expressed_miR\n";
	print R "Rscript $SH_sRNA_dir/sRNA_calculate_expression_according_blast.R $design_dir/config $miRBase_dir/miRNA.txt $miRBase_dir >> $LOG_dir/$ProgramID.04_miRBase.log\n\n";
	#&& cp expression_tmp expression\n\n";

	print R "# get CPM(TPM) data and plot\n";
	print R "Rscript $SH_sRNA_dir/sRNA_plot_TPM.R $miRBase_dir/expression $Cleandata_dir/reads_count.summary $miRBase_dir >> $LOG_dir/$ProgramID.04_miRBase.log\n\n";
	print R "# correlation and boxplot of expression between samples\n";
	print R "Rscript $SH_sRNA_dir/cor_pearson.r $miRBase_dir/CPM.txt $miRBase_dir/miRNA\n";
	print R "Rscript $SH_sRNA_dir/boxplot.R $miRBase_dir/CPM.txt $miRBase_dir/miRNA\n\n";
	print R "perl /PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/script/extract_fasta.pl $miRBase_dir/expressed_miR $mature $miRBase_dir/expressed_miR.fa\n";
	print R "Rscript $SH_sRNA_dir/cor_pearson.r $miRBase_dir/CPM.txt $miRBase_dir/miRNA\n";
	print R "Rscript /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib//Expression/PCA_DESeq/PCA_DESeq.r  $miRBase_dir/expression $design_dir/group.txt $miRBase_dir/\n\n";

	print R "# get precurse name for expressed miRNA\n";
	print R "perl $SH_sRNA_dir/sRNA_get_pre_according_mature.pl $miRBase_dir/expressed_miR $db_miRBase22_dir/mature_pre_family.txt 1> $miRBase_dir/expressed_pre 2>> $LOG_dir/$ProgramID.04_miRBase.log\n\n";

	print R "# get seq id mapped to miRBase\n";
	print R "cut -f 1 $miRBase_dir/miRNA.txt > $miRBase_dir/ex_id\n\n";
	close R;
}

##===================================================
## 5. novel
##===================================================
my $novel_dir="$ProgramDirectory/06_novel";
if ($index ne "none"){
	
	&OutDir($novel_dir);

	open R,">$SH_dir/$ProgramID.05_novel.sh";
	print R "# get seq unmapped to Rfam nor to miRBase, reads_novel.fa, exclude.fa\n";
	print R "perl $SH_sRNA_dir/sRNA_exclude_seqs_according_id.pl $Rfam_dir/reads_no_rfam.fa $miRBase_dir/ex_id $novel_dir/reads_novel.fa 1> $novel_dir/exclude.fa 2> $LOG_dir/$ProgramID.05_novel.log\n\n";

	unless(-e "$index.*ebwt"){
		print R "# build index for $index\n";
		print R "# bowtie-build $index $index\n\n";
	}
	print R "# get mapping info of reads(unmapped to Rfam nor to miRBase) to genome\n";
	print R "mapper_196.pl $novel_dir/reads_novel.fa -c -p $index -r 10 -t $novel_dir/reads_novel_vs_genome.arf -n -v >> $LOG_dir/$ProgramID.05_novel.log\n\n";

	print R "# get seq id mapped to Rfam and miRBase\n";
	print R "cat $Rfam_dir/ex_id $miRBase_dir/ex_id > $novel_dir/all_known_id\n\n";
	
	print R "# prepare_files_for_mireap, out: mireap.fa, mireap.map\n";
	print R "perl $SH_sRNA_dir/sRNA_prepare_files_for_mireap.pl $novel_dir/all_known_id $novel_dir/reads_novel_vs_genome.arf $novel_dir >> $LOG_dir/$ProgramID.05_novel.log\n\n";

	print R "# predict novel miRNA\n";
	print R "mireap.pl -i $novel_dir/mireap.fa -m $novel_dir/mireap.map -r $index -o $novel_dir/mireap_out -t $short >> $LOG_dir/$ProgramID.05_novel.log\n\n";

	print R "# get precurse for novel miRNA\n";
	print R "perl $SH_sRNA_dir/sRNA_extract_novel_precursor.pl $novel_dir/mireap_out/mireap-*.aln 1> $novel_dir/novel_precursor.fa 2>> $LOG_dir/$ProgramID.05_novel.log\n\n";

	print R "# get mature for novel miRNA\n";
	print R "cat $novel_dir/mireap_out/mireap-*.gff |awk '{if(\$3~/^mature/) print \$9}'|sed 's/;/ /g'|awk '{print \$1,\$4}'|sed 's/ID=/>/'|sed 's/Seq=//'|awk '{print \$1,\"\\n\",\$2}'|sed 's/ //'> $novel_dir/novel_mature.fa\n\n";
	
	print R "# get structure info\n";
	print R "mkdir $novel_dir/structure && cd $novel_dir/structure && RNAfold <$novel_dir/novel_precursor.fa >$novel_dir/structure.txt\n\n";
	
	print R "# tar results\n";
	print R "cd $novel_dir  && tar -zcvf structure.tar.gz structure\n\n";
	
	print R "# get novel miRNA id, MEFI > 0.85\n";
	print R "Rscript $SH_wlp_sRNA_dir/sRNA_filter_novel_miRNA_according_MFEI.R $novel_dir/structure.txt 0.85 $novel_dir >> $LOG_dir/$ProgramID.05_novel.log\n\n";

	print R "# get novel annotation, MEFI > 0.85\n";
	print R "perl $SH_sRNA_dir/sRNA_novel_miR_annotation.pl $novel_dir/MFEI_0.85.id $novel_dir/mireap_out/mireap-*.aln 1>  $novel_dir/novel_annotation.txt 2>> $LOG_dir/$ProgramID.05_novel.log\n\n";

	#print R "# split annotation\n";
	#print R "perl $SH_sRNA_dir/sRNA_split_annotation_result.pl $design_dir/config $novel_dir/novel_annotation.txt novel $novel_dir >> $LOG_dir/$ProgramID.05_novel.log\n\n";

	print R "# summary annotation for novel miRNA\n";
	print R "Rscript $SH_sRNA_dir/sRNA_piR_or_novel_annotation_summary.R $design_dir/config $novel_dir/novel_annotation.txt novel $novel_dir >> $LOG_dir/$ProgramID.05_novel.log\n\n";
	close R;
}


##===================================================
## 6. summary
##===================================================
my $summary_dir="$ProgramDirectory/07_summary";
&OutDir($summary_dir);
{
	open R,">$SH_dir/$ProgramID.06_summary.sh";

	print R "# get all annotation\n";
	if($index eq "none"){
		print R "perl $SH_sRNA_dir/sRNA_all_annotation_plant_nonovel.pl $smallRNASeq_dir/reads_collapsed.fa $miRBase_dir/miRNA.txt $Rfam_dir/Rfam.txt $summary_dir/all_annotation.txt > $LOG_dir/$ProgramID.06_summary.log\n\n";
	}else{
		print R "perl $SH_sRNA_dir/sRNA_all_annotation_plant.pl $smallRNASeq_dir/reads_collapsed.fa $miRBase_dir/miRNA.txt $Rfam_dir/Rfam.txt $novel_dir/novel_annotation.txt $summary_dir/all_annotation.txt > $LOG_dir/$ProgramID.06_summary.log\n\n";
	}

#	print R "# split annotation\n";
#	print R "perl $SH_sRNA_dir/sRNA_split_annotation_result.pl $design_dir/config $summary_dir/all_annotation.txt all $summary_dir >> $LOG_dir/$ProgramID.06_summary.log\n\n";
	print R "# summary annotation\n";
	print R "perl $SH_wlp_sRNA_dir/sRNA_all_annotation_summary.pl $summary_dir/all_annotation.txt $design_dir/config $summary_dir >> $LOG_dir/$ProgramID.06_summary.log\n\n";
close R;
}

##===================================================
## 7. DESeq Analysis
##===================================================
my $DEmiRNA_dir="$ProgramDirectory/08_DESeq";
&OutDir($DEmiRNA_dir);
{
	&OutDir("$DEmiRNA_dir/V_MA");
	&OutDir("$DEmiRNA_dir/heatmap");
	&OutDir("$DEmiRNA_dir/list");
	&OutDir("$DEmiRNA_dir/target");
	open R,">$SH_dir/$ProgramID.07_DESeq.sh";
	my $sys="# Process DESeq analysis\n";
	$sys.="perl $SH_wlp_sRNA_dir/DESeq_split.pl $miRBase_dir/expression $group_file $Contrast $DEmiRNA_dir\n\n";

	$sys.="#Plot V_MA and Get DEGs counts\n";
        $sys.="Rscript $SH_wlp_sRNA_dir/V_MA.R $DESeq_file $DEmiRNA_dir/V_MA\n";
        $sys.="perl $SH_wlp_sRNA_dir/DEG_count.pl $DEmiRNA_dir/DESeq expression $DEmiRNA_dir/\n\n";

	$sys.="#Plot heatmap for DEGs from each contrast \n";

	my $num=0;
	my $list_sh;

        open F,"$Contrast";
        while (<F>){
                chomp;
				next if(/^\#/);
                next unless(/\S/);
				$num++;
                my $vs=$_;
                $vs=~s/\t/_vs_/g;
                $list_sh.="cut -f 1 $DEmiRNA_dir/$vs.UP.xls $DEmiRNA_dir/$vs.DOWN.xls |grep -v \"id\" | sort |uniq > $DEmiRNA_dir/list/$vs\n";
                $list_sh.="Rscript $SH_wlp_sRNA_dir/heatmap.R $DEmiRNA_dir/list/$vs $miRBase_dir/CPM.txt $design_dir/$vs.sample $DEmiRNA_dir/heatmap/$vs\n";
        }
        $sys.=$list_sh;
        close F;
	    $sys.="cut -f 1 $DEmiRNA_dir/*.UP.xls $DEmiRNA_dir/*.DOWN.xls |grep -v \"id\" | sort |uniq > $DEmiRNA_dir/list/all\n\n";

		$sys.="\n#Get miRNA sequences for all DEGs \n";
		$sys.="perl $SH_sRNA_dir/extract_fasta.pl $DEmiRNA_dir/list/all $mature > $DEmiRNA_dir/target/all_DE_miR.fa\n\n";

		if($num>1){
			$sys.="#Plot heatmap for all DEGs\n";
	        $sys.="Rscript $SH_wlp_sRNA_dir/heatmap.R $DEmiRNA_dir/list/all $miRBase_dir/CPM.txt $group_file $DEmiRNA_dir/heatmap/all_DEmiRNA\n\n";
	        $sys.="Rscript /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib//DE/heatmap/heatmap.r -l $DEmiRNA_dir/list/all -exp $miRBase_dir/CPM.txt -sample $group_file -prefix $DEmiRNA_dir/heatmap/all -trend \n\n";
		}

		$sys.="#miRNA Target prediction for mRNA \n";
		if($Kind eq "Animal"){
			$sys.="miranda $DEmiRNA_dir/target/all_DE_miR.fa $UTR_gene -strict |grep \">>\" |sed 's/>//g' |cat $SH_wlp_sRNA_dir/miRNA_mRNA_gene_head - > $DEmiRNA_dir/target/miRNA_mRNA.txt \n\n";
		}elsif($Kind eq "Plant"){
			$sys.="psRobot_tar  -s $DEmiRNA_dir/target/all_DE_miR.fa -t $UTR_gene -o $DEmiRNA_dir/target/target.txt \n";
			$sys.="grep \">\" $DEmiRNA_dir/target/target.txt |sed 's/>//g'|perl -ne '{chomp;s/Score: //g;\@d=split(/\\t/,\$_);print \"\$d[0]\\t\$d[2]\\t\$d[1]\\n\"}' |sed 's/ \\t/\\t/'|cat $SH_wlp_sRNA_dir/Non_Reference/psRobot_head - > $DEmiRNA_dir/target/miRNA_mRNA.txt \n\n";
		}

		$sys.="#Split target prediction results for each contrast \n";
        open F,"$Contrast";
        while (<F>){
			chomp;
			next unless(/\S/);
			$num++;
			my $vs=$_;
			$vs=~s/\t/_vs_/g;

			if($UTR ne "."){
				$sys.="perl $SH_wlp_sRNA_dir/sRNA_split_target_result.pl $DEmiRNA_dir/list/$vs $DEmiRNA_dir/target/miRNA_mRNA.txt $DEmiRNA_dir/target/ $gene_mRNA  \n\n";
			}elsif($gene ne "."){
				$sys.="perl $SH_wlp_sRNA_dir/sRNA_split_target_result.pl $DEmiRNA_dir/list/$vs $DEmiRNA_dir/target/miRNA_mRNA.txt $DEmiRNA_dir/target/ \n\n";
			}
			$sys.="mkdir -p $DEmiRNA_dir/target/Enrichment/$vs && perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib//Enrichment/Gene_enrichment/Gene_enrichment.pl -o $DEmiRNA_dir/target/Enrichment/$vs -Annotation $Annotation -l $DEmiRNA_dir/target/gene_list/$vs -org  $short  && perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $DEmiRNA_dir/target/Enrichment/$vs/GO_enrichment.xls -o $DEmiRNA_dir/target/Enrichment/$vs/GO_enrichment.xlsx  && perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $DEmiRNA_dir/target/Enrichment/$vs/KEGG_enrichment.xls -o $DEmiRNA_dir/target/Enrichment/$vs/KEGG_enrichment.xlsx && sed -i '1i Gene ID' $DEmiRNA_dir/target/gene_list/$vs && perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Annotation/add_Annotation/add_Annotation.pl -i  $DEmiRNA_dir/target/gene_list/$vs -a $Annotation -o $DEmiRNA_dir/target/Enrichment/$vs/gene.txt && perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $DEmiRNA_dir/target/Enrichment/$vs/gene.txt -o  $DEmiRNA_dir/target/Enrichment/$vs/gene.xlsx \n\n"
		}
		close F;

		#$sys.="# Enrichment analysis \n";
		#$sys.="perl $SH_enrichment_dir/Pass_DESeq_list.pl -input $DEmiRNA_dir/target/gene_list -out_dir $DEmiRNA_dir/target/Enrichment -Annotation $Annotation\n\n";
        print R $sys;
	close R;
}

##===================================================
## 8. base bias, family, venn
##===================================================
my $bs_fml_dir="$ProgramDirectory/09_bias_family";
&OutDir($bs_fml_dir);
{
	&OutDir("$bs_fml_dir/bias");
	&OutDir("$bs_fml_dir/conservation");
	&OutDir("$bs_fml_dir/family");

	my $sys;
	#=============================================
	$sys.="# base bias analysis\n";
	$sys.="Rscript $SH_sRNA_dir/sRNA_plot_bias.R $mature $bs_fml_dir/bias\n\n";

	#============================================
	$sys.="# miRNA conservation analysis\n";
	$sys.="perl $SH_sRNA_dir/sRNA_add_length.pl $db_for_conservation > $bs_fml_dir/conservation/db.fa\n";

	$sys.="perl $SH_sRNA_dir/sRNA_add_length.pl $mature > $bs_fml_dir/conservation/query.fa\n";
	
	$sys.="makeblastdb -in $bs_fml_dir/conservation/db.fa -dbtype nucl\n";
	
	$sys.=" blastn -query $bs_fml_dir/conservation/query.fa -db $bs_fml_dir/conservation/db.fa -word_size 4 -outfmt 6 -max_target_seqs 10 -num_threads 10 -out $bs_fml_dir/conservation/blast_outn -evalue 0.001\n";
	
	$sys.="perl $SH_sRNA_dir/Conservation.pl $bs_fml_dir/conservation/blast_outn $bs_fml_dir/conservation/ \n\n";
	#============================================
	$sys.="# miRNA family analysis\n";
	$sys.="perl $SH_sRNA_flow_dir/sRNA_miR_family_analyse.pl $miRBase_dir/expressed_pre $db_miRBase22_dir/miFam.dat $bs_fml_dir/family/family.txt\n\n";

	open R,">$SH_dir/$ProgramID.08_bias_family.sh";
	print R "$sys";
	close R;
}

##===================================================
## 9.summary
##===================================================
my $results_dir="$ProgramDirectory/10_Results";
&OutDir($results_dir);
{

	my $sys;
	$sys.="# 01_Rawdata\n";
	&OutDir("$results_dir/01_Rawdata");
	{
		&OutDir("$results_dir/01_Rawdata/Picture");
		open F,$Data;
		while (<F>) {
			next unless(/\S/);
			chomp;
			next if(/^\#/);
			my ($sample,$fq)=(split("\t",$_))[0,3];
			#$sys.="mv $fq $results_dir/01_Rawdata \n\n";
			$sys.="cp $ProgramDirectory/02_Cleandata/$sample\_length_distribution.pdf $results_dir/01_Rawdata/Picture \n\n";
			$sys.="cp $ProgramDirectory/02_Cleandata/$sample\_length_distribution.png $results_dir/01_Rawdata/Picture \n\n";
		}
		close F;
		$sys.="less $Data |awk 'BEGIN{FS=OFS=\"\\t\"}NR==FNR{a[\$1]=\$1\"\\t\"\$3;next}{if(\$1 in a)\$1=a[\$1];print}' - $ProgramDirectory/02_Cleandata/reads_count.summary|sed 's/Sample\\t/Sample\\tFLAG\\t/' > $results_dir/01_Rawdata/reads_count.summary.txt \n";
		$sys.="perl $SH_sRNA_dir/excel.pl -i $results_dir/01_Rawdata/reads_count.summary.txt -o $results_dir/01_Rawdata/reads_count.summary.xlsx\n\n";
	}
	$sys.="# 02_smallRNA_Sequence\n";
	&OutDir("$results_dir/02_smallRNA_Sequence");
	{
		$sys.="cp $ProgramDirectory/03_smallRNASeq/reads_collapsed.fa $results_dir/02_smallRNA_Sequence && gzip $results_dir/02_smallRNA_Sequence/reads_collapsed.fa\n\n";
		$sys.="cp $ProgramDirectory/03_smallRNASeq/*pdf $ProgramDirectory/03_smallRNASeq/*png $results_dir/02_smallRNA_Sequence\n\n";
		#$sys.="cp $ProgramDirectory/03_smallRNASeq/*png $ProgramDirectory/03_smallRNASeq/*png $results_dir/02_smallRNA_Sequence\n\n";

		$sys.="cp $ProgramDirectory/03_smallRNASeq/all.seq.count $results_dir/02_smallRNA_Sequence/all.seq.count.txt\n";
		#$sys.="perl $SH_sRNA_dir/excel.pl -i $results_dir/02_smallRNA_Sequence/all.seq.count.txt -o $results_dir/02_smallRNA_Sequence/all.seq.count.xlsx \n";
		$sys.="gzip $results_dir/02_smallRNA_Sequence/all.seq.count.txt \n\n";
	}

	$sys.="# 03_Annotation\n";
	&OutDir("$results_dir/03_Annotation");
	{
		{&OutDir("$results_dir/03_Annotation/ncRNA");
			$sys.="# ncRNA\n";
			$sys.="cp $Rfam_dir/Rfam.txt $results_dir/03_Annotation/ncRNA && gzip $results_dir/03_Annotation/ncRNA/Rfam.txt\n";
			$sys.="cp $Rfam_dir/Rfam_total.summary $results_dir/03_Annotation/ncRNA/Rfam_total.summary.txt \n";
			$sys.="cp $Rfam_dir/Rfam_unique.summary $results_dir/03_Annotation/ncRNA/Rfam_unique.summary.txt \n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $results_dir/03_Annotation/ncRNA/Rfam_total.summary.txt -o $results_dir/03_Annotation/ncRNA/Rfam_total.summary.xlsx \n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $results_dir/03_Annotation/ncRNA/Rfam_unique.summary.txt -o $results_dir/03_Annotation/ncRNA/Rfam_unique.summary.xlsx \n\n";
		}

		{&OutDir("$results_dir/03_Annotation/miRNA");
			$sys.="# miRNA\n";
			$sys.="cp $ProgramDirectory/05_miRBase/miRNA.summary $results_dir/03_Annotation/miRNA/miRNA.summary.txt\n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/05_miRBase/miRNA.summary -o $results_dir/03_Annotation/miRNA/miRNA.summary.xlsx\n";
			$sys.="cp $ProgramDirectory/05_miRBase/miRNA.txt $results_dir/03_Annotation/miRNA/miRNA.txt\n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/05_miRBase/miRNA.txt -o $results_dir/03_Annotation/miRNA/miRNA.xlsx\n";
			$sys.="cp $ProgramDirectory/05_miRBase/expressed_miR.fa $results_dir/03_Annotation/miRNA\n";
		}

		if($index ne "none"){
			&OutDir("$results_dir/03_Annotation/novel");
			$sys.="# novel\n";
			$sys.="cp $ProgramDirectory/06_novel/mireap_out/*aln $ProgramDirectory/06_novel/mireap_out/*gff $results_dir/03_Annotation/novel\n\n";

			$sys.="cp $ProgramDirectory/06_novel/MFEI.txt $results_dir/03_Annotation/novel\n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/06_novel/MFEI.txt -o $results_dir/03_Annotation/novel/MFEI.xlsx\n\n";

			$sys.="cp $ProgramDirectory/06_novel/MFEI_0.85.id $results_dir/03_Annotation/novel\n\n";

			$sys.="cp $ProgramDirectory/06_novel/novel_annotation.summary $results_dir/03_Annotation/novel/novel_annotation.summary.txt\n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/06_novel/novel_annotation.summary -o $results_dir/03_Annotation/novel/novel_annotation.summary.xlsx\n\n";

			$sys.="cp $ProgramDirectory/06_novel/novel_annotation.txt $results_dir/03_Annotation/novel\n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/06_novel/novel_annotation.txt -o $results_dir/03_Annotation/novel/novel_annotation.xlsx\n\n";

			$sys.="cp $ProgramDirectory/06_novel/novel_mature.fa $results_dir/03_Annotation/novel\n";
			$sys.="cp $ProgramDirectory/06_novel/novel_precursor.fa $results_dir/03_Annotation/novel\n\n";

			#$sys.="cp $ProgramDirectory/06_novel/reads_novel.fa $results_dir/03_Annotation/novel\n";
			$sys.="cp $ProgramDirectory/06_novel/structure.txt $results_dir/03_Annotation/novel\n";
			#$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/06_novel/structure.txt -o $results_dir/03_Annotation/novel/structure.xlsx\n\n";

			$sys.="cp $ProgramDirectory/06_novel/structure.tar.gz $results_dir/03_Annotation/novel\n\n";
		}
		{#summary
			$sys.="# summary\n";
			$sys.="cp $ProgramDirectory/07_summary/all_annotation_summary_total.txt $results_dir/03_Annotation/all_annotation_summary_total.txt \n";
			$sys.="cp $ProgramDirectory/07_summary/all_annotation_summary_unique.txt $results_dir/03_Annotation/all_annotation_summary_unique.txt \n";
			$sys.="cp $ProgramDirectory/07_summary/all_annotation.txt $results_dir/03_Annotation/all_annotation.txt && gzip $results_dir/03_Annotation/all_annotation.txt \n";
			$sys.="cp $ProgramDirectory/07_summary/composition_total.pdf $results_dir/03_Annotation/composition_total.pdf \n";
			$sys.="cp $ProgramDirectory/07_summary/composition_total.png $results_dir/03_Annotation/composition_total.png \n";
			$sys.="cp $ProgramDirectory/07_summary/composition_uniq.pdf $results_dir/03_Annotation/composition_unique.pdf \n\n";
			$sys.="cp $ProgramDirectory/07_summary/composition_uniq.png $results_dir/03_Annotation/composition_unique.png \n\n";

			$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/07_summary/all_annotation_summary_total.txt -o $results_dir/03_Annotation/all_annotation_summary_total.xlsx \n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/07_summary/all_annotation_summary_unique.txt -o $results_dir/03_Annotation/all_annotation_summary_unique.xlsx \n";
			$sys.="cp $ProgramDirectory/07_summary/all_annotation.txt $results_dir/03_Annotation/";
			#$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/07_summary/all_annotation.txt -o $results_dir/03_Annotation/all_annotation.xlsx && gzip $results_dir/03_Annotation/all_annotation.txt \n\n";
		}
	}

	$sys.="# 04_miRNA_character\n";
	&OutDir("$results_dir/04_miRNA_character");
	{
		$sys.="# bias \n";
		&OutDir("$results_dir/04_miRNA_character/bias");
		$sys.="cp $ProgramDirectory/09_bias_family/bias/miRNA_First_Nucleotide_Bias.pdf $results_dir/04_miRNA_character/bias/ \n";
		$sys.="cp $ProgramDirectory/09_bias_family/bias/miRNA_First_Nucleotide_Bias.png $results_dir/04_miRNA_character/bias/ \n";
		$sys.="cp $ProgramDirectory/09_bias_family/bias/miRNA_Nucleotide_Bias_at_Each_Position.pdf $results_dir/04_miRNA_character/bias/ \n\n";
		$sys.="cp $ProgramDirectory/09_bias_family/bias/miRNA_Nucleotide_Bias_at_Each_Position.png $results_dir/04_miRNA_character/bias/ \n\n";

		$sys.="# conservation\n";
		&OutDir("$results_dir/04_miRNA_character/conservation");
		$sys.="cp $ProgramDirectory/09_bias_family/conservation/conservation.result $results_dir/04_miRNA_character/conservation/conservation.result.txt \n\n";
		$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/09_bias_family/conservation/conservation.result -o $results_dir/04_miRNA_character/conservation/conservation.result.xlsx \n\n";

		$sys.="# family\n";
		&OutDir("$results_dir/04_miRNA_character/family");
		$sys.="cp $ProgramDirectory/09_bias_family/family/family.txt $results_dir/04_miRNA_character/family/family.txt \n\n";
		$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/09_bias_family/family/family.txt -o $results_dir/04_miRNA_character/family/family.xlsx \n\n";

	}

	$sys.="# 05_miRNA_expression\n";
	&OutDir("$results_dir/05_miRNA_expression");
	{
		$sys.="# 05_miRNA_expression/Expression\n";
		&OutDir("$results_dir/05_miRNA_expression/Expression");
		{
			$sys.="cp $ProgramDirectory/05_miRBase/expression $results_dir/05_miRNA_expression/Expression/expression.txt\n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i  $ProgramDirectory/05_miRBase/expression -o $results_dir/05_miRNA_expression/Expression/expression.xlsx\n";
			$sys.="cp $ProgramDirectory/05_miRBase/CPM.pdf $results_dir/05_miRNA_expression/Expression/\n";
			$sys.="cp $ProgramDirectory/05_miRBase/CPM.png $results_dir/05_miRNA_expression/Expression/\n";
			$sys.="cp $ProgramDirectory/05_miRBase/CPM.txt $results_dir/05_miRNA_expression/Expression/CPM.txt\n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/05_miRBase/CPM.txt -o $results_dir/05_miRNA_expression/Expression/CPM.xlsx\n\n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/05_miRBase/PCA.txt -o $results_dir/05_miRNA_expression/Expression/PCA.xlsx\n";
			$sys.="cp $ProgramDirectory/05_miRBase/miRNA.boxplot.p* $ProgramDirectory/05_miRBase/miRNA.cor_pearson.p* $results_dir/05_miRNA_expression/Expression/\n";
			$sys.="cp $ProgramDirectory/05_miRBase/PCA*   $results_dir/05_miRNA_expression/Expression/\n";
		}
		$sys.="# 05_miRNA_expression/DESeq\n";
		&OutDir("$results_dir/05_miRNA_expression/DESeq");
		&OutDir("$results_dir/05_miRNA_expression/V_MA");
		&OutDir("$results_dir/05_miRNA_expression/heatmap");
		&OutDir("$results_dir/05_miRNA_expression/trend");
		{
			open F,"$Contrast";
			while (<F>){
				chomp;
				next if(/^\#/);
				next unless(/\S/);
				my $vs=$_;
				$vs=~s/\t/_vs_/g;
					$sys.="cp $ProgramDirectory/08_DESeq/tmp_DESeq/$vs.miRNA.DESeq_results.txt $results_dir/05_miRNA_expression/DESeq/$vs.miRNA.DESeq_results.txt \n";
					$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/08_DESeq/tmp_DESeq/$vs.miRNA.DESeq_results.txt -o $results_dir/05_miRNA_expression/DESeq/$vs.miRNA.DESeq_results.xlsx \n";
					$sys.="cp $ProgramDirectory/08_DESeq/V_MA/$vs* $results_dir/05_miRNA_expression/V_MA \n";
					$sys.="cp $ProgramDirectory/08_DESeq/heatmap/$vs* $results_dir/05_miRNA_expression/heatmap \n";
					$sys.="cp $ProgramDirectory/08_DESeq/heatmap/all.p* $results_dir/05_miRNA_expression/heatmap \n";
					$sys.="cp $ProgramDirectory/08_DESeq/heatmap/all_cluster* $results_dir/05_miRNA_expression/trend \n";
					$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/08_DESeq/heatmap/all_cluster.txt  -o $results_dir/05_miRNA_expression/trend/all_cluster.xlsx \n";
			}
			close F;
			$sys.="cp $ProgramDirectory/08_DESeq/DEG_count.txt $results_dir/05_miRNA_expression/DESeq/DEG_count.txt \n";
			$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/08_DESeq/DEG_count.txt -o $results_dir/05_miRNA_expression/DESeq/DEG_count.xlsx\n\n";
		}
	}

	$sys.="# 06_miRNA_target\n";
	&OutDir("$results_dir/06_miRNA_target");
	{
			open F,"$Contrast";
			while (<F>){
				chomp;
				next unless(/\S/);
				my $vs=$_;
				$vs=~s/\t/_vs_/g;
				$sys.="cp $ProgramDirectory/08_DESeq/target/miRNA_mRNA/$vs.txt $results_dir/06_miRNA_target\n";
				$sys.="perl $SH_sRNA_dir/excel.pl -i $ProgramDirectory/08_DESeq/target/miRNA_mRNA/$vs.txt -o $results_dir/06_miRNA_target/$vs.xlsx\n";
				$sys.="cp $ProgramDirectory/08_DESeq/target/Enrichment/$vs/GO_Enrichment.xls $results_dir/06_miRNA_target/$vs.GO_Enrichment.txt \n";
				$sys.="cp $ProgramDirectory/08_DESeq/target/Enrichment/$vs/KEGG_Enrichment.xls $results_dir/06_miRNA_target/$vs.KEGG_Enrichment.txt \n";
				$sys.="cp $ProgramDirectory/08_DESeq/target/Enrichment/$vs/richfactor.pdf $results_dir/06_miRNA_target/$vs.richfactor.pdf \n";
				$sys.="cp $ProgramDirectory/08_DESeq/target/Enrichment/$vs/richfactor.pdf.png $results_dir/06_miRNA_target/$vs.richfactor.png \n";
			}
	}

	open R,">$SH_dir/$ProgramID.09_Results.sh";
	print R $sys;
	close R;
}



sub config{
	my $config_file=$_[0];
	my %config;
	open F,$config_file;
	while (<F>){
		next if(/^\$\$/);
		next if(/^\#/);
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
               $sys="rm -r $out_dir";
        }
        $sys.="\n mkdir $out_dir";
        unless(-e $out_dir){system(`$sys`)};
}

sub Design {
	my ($ProgramDirectory,$Data,$Contrast)=@_;

	my %vs;
	my $contrast1;
	open F,$Contrast;
	while (<F>) {
		next unless(/\S/);
		next if(/^\#/);
		chomp;
		my ($ctrl,$case)=split(/\t/,$_);
		$contrast1.="$ctrl\_vs_$case	$ProgramDirectory/08_DESeq/DESeq/expression.$ctrl\_vs_$case.DESeq.DE_results\n";
		$vs{"$ctrl\_vs_$case"}=1;
	}
	close F;
	
	my %group;
	my %unigene;
	my $cfg1;
	my $cfg2;
	my $group1;
	open F,$Data;
	while (<F>) {
		next unless(/\S/);
		next if(/^\#/);
		chomp;
		my ($sample,$group,$chrct3,$fq)=split(/\t/,$_);
		$cfg1.="$sample	$fq	$group	$chrct3\n";
		$cfg2.="$ProgramDirectory/02_Cleandata/$sample.fq	$chrct3\n";
		$group1.="$group	$sample\n";
		$group{$group}{$sample}=1;
		$unigene{$group}{"$sample\_unique.fa"}=1;
	}
	close F;

	open R1,">$ProgramDirectory/design/config";
	print R1 $cfg1;
	close R1;

	open R1,">$ProgramDirectory/design/config_mirdeep";
	print R1 $cfg2;
	close R1;

	open R1,">$ProgramDirectory/design/group.txt";
	print R1 $group1;
	close R1;

	open R1,">$ProgramDirectory/design/DESeq_file";
	print R1 $contrast1;
	close R1;

	foreach my $vs (keys %vs) {
		my ($ctrl,$case)=split("_vs_",$vs);
		my @sample1=(sort(keys %{$group{$ctrl}}));
		my @sample2=(sort(keys %{$group{$case}}));
		my $sample1=join("\n$ctrl\t",@sample1);
		$sample1="$ctrl\t$sample1";
		my $sample2=join("\n$case\t",@sample2);
		$sample2="$case\t$sample2";
		open R,">$ProgramDirectory/design/$vs.sample";
		print R "$sample1\n$sample2\n";
		close R;
	}
	return(\%unigene);
}

