outdir=$1
#报告示例样本和比较组
Iso_sample=$2
RNA_sample=$3
compare=$4
if [ $# != 4 ] ; then
        echo ""
        echo "USAGE: sh $0 outdir Iso_sample oRNA_sample compare"
                echo "USAGE: sh $0 outdir  Development FE1 FE_vs_BS"
        echo ""
        exit 1;
fi

mkdir -p ${outdir}/report/pictures/   ${outdir}/report/table/
cp /PERSONALBIO/work/transcriptome/t10/bin/R_and_D/md_To_report/IsoSeq_RNA/table/content.txt ${outdir}/report/table/
##############################准备#######################
#library_info.txt
#project.txt
cat ${outdir}/02_Filter/Clean_cutData/*.summary | csvtk -t cut -f 1,2,3,12,6,11,13,14,15,26,27 | sed  '1p;/Sample/d'  > ${outdir}/Table/summary.xls
less ${outdir}/Table/summary.xls |cut -f1-7 > ${outdir}/Table/raw_info.txt
less ${outdir}/Table/summary.xls |cut -f1,8- > ${outdir}/Table/clean_info.txt


cp ${outdir}/01_IsoSeq/ccs/${Iso_sample}*Length.png ${outdir}/report/pictures/roiLength.png
cp ${outdir}/01_IsoSeq/ccs/${Iso_sample}*.Quality.png        ${outdir}/report/pictures/roiQuality.png
cp ${outdir}/01_IsoSeq/ccs/${Iso_sample}*.Num_of_Passes.png  ${outdir}/report/pictures/roiPasses.png
cp ${outdir}/01_IsoSeq/classify/${Iso_sample}/ROI_classification.png   ${outdir}/report/pictures/roiClassification.png

cp      ${outdir}/02_Filter/FastQC/${RNA_sample}_R1_fastqc/Images/per_base_quality.png  ${outdir}/report/pictures/qc1.png
cp      ${outdir}/02_Filter/FastQC/${RNA_sample}_R1_fastqc/Images/per_base_sequence_content.png ${outdir}/report/pictures/qc2.png
cp      ${outdir}/02_Filter/FastQC/${RNA_sample}_R1_fastqc/Images/per_sequence_quality.png      ${outdir}/report/pictures/qc3.png
cp      ${outdir}/03_Map/${Iso_sample}/all.gene_vs_isoform.min_fl_2.png ${outdir}/report/pictures/rarefaction.png
cp      ${outdir}/03_Map/Merge/*__venn.png ${outdir}/report/pictures/chainSample.png
cp      ${outdir}/04_SQANTI/Merge/IsoformsNumberPerGene.png       ${outdir}/report/pictures/transcriptNumberDistribute.png
cp      ${outdir}/04_SQANTI/Merge/IsoformsNumberForKnownOrNovelGenes.png  ${outdir}/report/pictures/transcriptNumberDistribute2.png
cp      ${outdir}/04_SQANTI/Merge/transcriptLengthForSqantiSubtype.png    ${outdir}/report/pictures/transcriptLengthForSqantiSubtype.png
cp      ${outdir}/04_SQANTI/Merge/SpliceJunctionDistributeForSqantiSubtype.png    ${outdir}/report/pictures/junctionDistribute.png
cp      ${outdir}/04_SQANTI/Merge/JunctionWithShortReadSuport.png ${outdir}/report/pictures/junctionWithShortReadSuport.png
cp      ${outdir}/08_Annotation/Annotation/BlastNR/NR_species_distribution.png    ${outdir}/report/pictures/nrSpecies.png
cp      ${outdir}/08_Annotation/Annotation/BlastNR/NR_evalue_distribution.png     ${outdir}/report/pictures/nrEvalue.png
cp      ${outdir}/08_Annotation/Annotation/BlastNR/NR_identity_distribution.png   ${outdir}/report/pictures/nrIdentity.png
cp      ${outdir}/08_Annotation/Annotation/GO/GO_level2.pdf.png   ${outdir}/report/pictures/GOlevel2.png
cp      ${outdir}/08_Annotation/Annotation/KEGG/KEGG.pdf.png      ${outdir}/report/pictures/KEGGlevel2.png
cp      ${outdir}/08_Annotation/Annotation/eggNOG/eggNOG.catogery.png     ${outdir}/report/pictures/eggNOGlevel2.png
cp      ${outdir}/05_Fusion/Merge/fusion_circos.png       ${outdir}/report/pictures/fusionCircos.png
cp      ${outdir}/09_Expression/Picture/density.png ${outdir}/report/pictures/fpkmDistribution.png
cp      ${outdir}/09_Expression/Picture/PCA.png   ${outdir}/report/pictures/pca.png
cp      ${outdir}/10_DEG/heatmap/heatmap.png      ${outdir}/report/pictures/heatmap.png
cp      ${outdir}/09_Expression/Picture/cor_pearson.png report/pictures/correlation.png
cp      ${outdir}/11_Enrichment/${compare}/GO_enrichment_pvalue_barplot.png       ${outdir}/report/pictures/goEnrichmentBar.png
cp      ${outdir}/11_Enrichment/${compare}/GO.richfactor.png      ${outdir}/report/pictures/goEnrichmentDot.png
cp      ${outdir}/11_Enrichment/${compare}/topGO_BP_top10.png     ${outdir}/report/pictures/topGO.png
cp      ${outdir}/11_Enrichment/${compare}/KEGG_enrichment_pvalue_barplot.png     ${outdir}/report/pictures/keggEnrichmentBar.png
cp      ${outdir}/11_Enrichment/${compare}/KEGG.richfactor.png    ${outdir}/report/pictures/keggEnrichmentDot.png
cp      ${outdir}/Table/library_info.txt        ${outdir}/report/table/table1.txt
cp      ${outdir}/01_IsoSeq/all.ROI.summary       ${outdir}/report/table/table2.txt
cp      ${outdir}/01_IsoSeq/all.classify.summary  ${outdir}/report/table/table3.txt
cp      ${outdir}/01_IsoSeq/all.HQ.summary        ${outdir}/report/table/table4.txt
cp      ${outdir}/Table/raw_info.txt    ${outdir}/report/table/table5.txt
cp      ${outdir}/Tableclean_info.txt  ${outdir}/report/table/table6.txt
cp      ${outdir}/03_Map/map_summary.txt ${outdir}/report/table/table7.txt
cp      ${outdir}/03_Map/minimap2/all.collapsed.summary   ${outdir}/report/table/table8.txt
head  -20   ${outdir}/03_Map/Merge/all_samples.chained_ids.txt > ${outdir}/report/table/table9.txt
cp      ${outdir}/04_SQANTI/TranscriptPerSqantiType.xls   ${outdir}/report/table/table10.txt
cp      ${outdir}/04_SQANTI/TranscriptGeneClassification.xls      ${outdir}/report/table/table11.txt
cp      ${outdir}/04_SQANTI/SpliceJunctionClassification.xls      ${outdir}/report/table/table12.txt
cp      ${outdir}/04_SQANTI/junctionSupported.summary     ${outdir}/report/table/table13.txt
cp      ${outdir}/08_Annotation/ORF/orf.summary   ${outdir}/report/table/table14.txt
cp      ${outdir}/08_Annotation/Annotation/annotation.summary.xls ${outdir}/report/table/table15.txt
cp      ${outdir}/13_LncRNA/lncRNA.summary        ${outdir}/report/table/table16.txt
cp      ${outdir}/12_UTR/UTR_result       ${outdir}/report/table/table17.txt
cp      ${outdir}/06_AS/AS_statistics.txt ${outdir}/report/table/table18.txt
head    ${outdir}/05_Fusion/Merge/fusion.loci.txt > ${outdir}/report/table/table19.txt
cp     ${outdir}/07_APA/APA_summary.txt  ${outdir}/report/table/table20.txt
cp     ${outdir}/07_APA/${Iso_sample}/tapis_out/polyA_summary.csv    ${outdir}/report/table/table21.txt
head    ${outdir}/09_Expression/transcript.fpkm.xls     >  ${outdir}/report/table/table22.txt
cp      ${outdir}/10_DEG/DESeq_Results/DEG_stat.txt       ${outdir}/report/table/table23.txt
head    ${outdir}/11_Enrichment/${compare}/GO_enrichment.xls     >  ${outdir}/report/table/table24.txt
head    ${outdir}/11_Enrichment/${compare}/KEGG_enrichment.xls   >  ${outdir}/report/table/table25.txt

#report
cp -r /PERSONALBIO/work/transcriptome/t10/bin/R_and_D/md_To_report/IsoSeq_RNA/static ${outdir}/report/
/Business/psn_company/Work/Transcriptome/T10/software/Python3/bin/python3 /PERSONALBIO/work/transcriptome/t10/bin/R_and_D/md_To_report/IsoSeq_RNA/md2html.py /PERSONALBIO/work/transcriptome/t10/bin/R_and_D/md_To_report/IsoSeq_RNA/report.md > ${outdir}/report/report.html



####结果整理拷贝
mkdir -p ${outdir}/Result/02_IsoSeq ${outdir}/Result/03_Map ${outdir}/Result/04_SQANTI ${outdir}/Result/05_ORF/ ${outdir}/Result/06_Annotation/ ${outdir}/Result/07_LncRNA/ ${outdir}/Result/08_UTR/ ${outdir}/Result/09_AS/ ${outdir}/Result/10_APA/ ${outdir}/Result/11_FusionGene/ ${outdir}/Result/12_Expression/ ${outdir}/Result/13_DE/ ${outdir}/Result/14_Enrichment/
#02_IsoSeq
# mkdir ${outdir}/Result/02_IsoSeq
cp -r ${outdir}/01_IsoSeq/ccs/ ${outdir}/01_IsoSeq/classify ${outdir}/Result/02_IsoSeq
for i in `less ${outdir}/config/IsoSeq_sample.txt |cut -f 1|xargs`;do ln -s ${outdir}/01_IsoSeq/${i} ${outdir}/Result/02_IsoSeq;done

#03_Map
for i in `less ${outdir}/config/IsoSeq_sample.txt |cut -f 1|xargs` ;do mkdir -p ${outdir}/Result/03_Map/${i};cp ${outdir}/03_Map/${i}/all.gene_vs_isoform.min_fl_2.pdf ${outdir}/03_Map/${i}/all.gene_vs_isoform.min_fl_2.png ${outdir}/03_Map/${i}/hq_isoforms.sorted.bam ${outdir}/03_Map/${i}/map.collapsed.filtered.abundance.txt ${outdir}/03_Map/${i}/map.collapsed.filtered.gff ${outdir}/03_Map/${i}/map.collapsed.filtered.rep.fa ${outdir}/03_Map/${i}/map.ignored_ids.txt  ${outdir}/Result/03_Map/${i};done
mkdir -p ${outdir}/Result/03_Map/Merge;cp ${outdir}/03_Map/Merge/*venn.* ${outdir}/03_Map/Merge/all_samples.chained_count.txt ${outdir}/03_Map/Merge/all_samples.chained.gff ${outdir}/03_Map/Merge/all_samples.chained_ids.txt ${outdir}/03_Map/Merge/all_samples.chained.rep.fa ${outdir}/Result/03_Map/Merge
write_excel.pl -i ${outdir}/03_Map/map_summary.txt -o ${outdir}/Result/03_Map/map_summary.xlsx

##04
for i in `less ${outdir}/config/IsoSeq_sample.txt |cut -f 1|xargs` ;do mkdir -p ${outdir}/Result/04_SQANTI/${i}/picture;cp ${outdir}/04_SQANTI/${i}/map.collapsed.filtered_classification.txt ${outdir}/04_SQANTI/${i}/map.collapsed.filtered_corrected.gtf ${outdir}/04_SQANTI/${i}/map.collapsed.filtered_corrected.gtf.cds.gff ${outdir}/04_SQANTI/${i}/map.collapsed.filtered_junctions.txt ${outdir}/04_SQANTI/${i}/map.collapsed.filtered_sqanti_report.pdf ${outdir}/Result/04_SQANTI/${i};cp ${outdir}/04_SQANTI/${i}/*pdf ${outdir}/Result/04_SQANTI/${i}/picture; cp ${outdir}/04_SQANTI/${i}/*png ${outdir}/Result/04_SQANTI/${i}/picture;done
mkdir -p ${outdir}/Result/04_SQANTI/Merge/
cp ${outdir}/04_SQANTI/Merge/all_samples.chained_classification.txt ${outdir}/04_SQANTI/Merge/all_samples.chained_corrected.fasta ${outdir}/04_SQANTI/Merge/all_samples.chained_corrected.gtf ${outdir}/04_SQANTI/Merge/all_samples.chained_corrected.gtf.cds.gff ${outdir}/04_SQANTI/Merge/all_samples.chained_junctions.txt ${outdir}/04_SQANTI/Merge/all_samples.chained_sqanti_report.pdf ${outdir}/Result/04_SQANTI/Merge/
cp ${outdir}/04_SQANTI/Merge/*pdf ${outdir}/04_SQANTI/Merge/*png ${outdir}/Result/04_SQANTI/Merge/picture/

cp ${outdir}/08_Annotation/ORF/transdecoder.* ${outdir}/Result/05_ORF/

##06
mkdir -p ${outdir}/Result/06_Annotation/eggNOG ${outdir}/Result/06_Annotation/GO  ${outdir}/Result/06_Annotation/KEGG  ${outdir}/Result/06_Annotation/NR  ${outdir}/Result/06_Annotation/Swissprot
cp ${outdir}/08_Annotation/Annotation/* ${outdir}/Result/06_Annotation/
cp ${outdir}/08_Annotation/Annotation/eggNOG/eggNOG.catogery.* ${outdir}/Result/06_Annotation/eggNOG
cp ${outdir}/08_Annotation/Annotation/GO/GO_level2.* ${outdir}/Result/06_Annotation/GO
cp ${outdir}/08_Annotation/Annotation/KEGG/KEGG.pdf* ${outdir}/08_Annotation/Annotation/KEGG/kegg.txt ${outdir}/Result/06_Annotation/KEGG
write_excel.pl -i  ${outdir}/08_Annotation/Annotation/Swissprot/swissprot.tophit  -o ${outdir}/08_Annotation/Annotation/Swissprot/swissprot.tophit.xlsx
cp ${outdir}/08_Annotation/Annotation/BlastNR/* ${outdir}/08_Annotation/Annotation/NR
#07
write_excel.pl -i ${outdir}/13_LncRNA/result.txt -o ${outdir}/Result/07_LncRNA/LncRNA_result.xlsx

write_excel.pl -i ${outdir}/12_UTR/UTR_result  -o ${outdir}/Result/08_UTR/UTR_result.xlsx
#09
for i in `less ${outdir}/config/IsoSeq_sample.txt |cut -f 1|xargs` ;do mkdir -p ${outdir}/Result/09_AS/${i};cp ${outdir}/06_AS/${i}/GeneWithAs.txt ${outdir}/${outdir}/Result/09_AS/${i}/;mv ${outdir}/06_AS/${i}/Picture/ ${outdir}/Result/09_AS/${i};done
cp ${outdir}/06_AS/AS_statistics.* ${outdir}/Result/09_AS/


for i in `less ${outdir}/config/IsoSeq_sample.txt |cut -f 1|xargs` ;do mkdir -p ${outdir}/Result/10_APA/${i};cp -r ${outdir}/07_APA/${i}/tapis_out/polyAFigures ${outdir}/07_APA/${i}/tapis_out/polyA_summary.csv ${outdir}/Result/10_APA/${i};done
cp ${outdir}/07_APA/APA_summary.* ${outdir}/Result/10_APA

for i in `less ${outdir}/config/IsoSeq_sample.txt |cut -f 1|xargs` ;do mkdir -p ${outdir}/Result/11_FusionGene/${i} ;cp ${outdir}/05_Fusion/${i}/hq_isoforms.fasta.fusion* ${outdir}/Result/11_FusionGene/${i};less ${outdir}/05_Fusion/${i}/fusion.loci.txt |sed  '1i Isoform\tPosition\tPart1_transid\tPart2_transid' > ${outdir}/Result/11_FusionGene/${i}/fusion.gene.txt ;write_excel.pl -i ${outdir}/Result/11_FusionGene/${i}/fusion.gene.txt -o ${outdir}/Result/11_FusionGene/${i}/fusion.gene.xlsx;cp ${outdir}/05_Fusion/${i}/fusion_circos.* ${outdir}/Result/11_FusionGene/${i};done
mkdir ${outdir}/Result/11_FusionGene/Merge
cp ${outdir}/05_Fusion/Merge/all_samples.chained_classification.txt ${outdir}/05_Fusion/Merge/all_samples.chained_count.txt ${outdir}/05_Fusion/Merge/all_samples.chained.gff ${outdir}/05_Fusion/Merge/all_samples.chained_ids.txt ${outdir}/05_Fusion/Merge/all_samples.chained_junctions.txt ${outdir}/05_Fusion/Merge/all_samples.chained.rep.fa ${outdir}/05_Fusion/Merge/all_samples.chained_sqanti_report.pdf  ${outdir}/05_Fusion/Merge/fusion_circos.p* ${outdir}/Result/11_FusionGene/Merge/
less ${outdir}/05_Fusion/Merge/fusion.loci.txt|sed  '1i Isoform\tPosition\tPart1_transid\tPart2_transid' > ${outdir}/Result/11_FusionGene/Merge/fusion.gene.txt
write_excel.pl -i ${outdir}/Result/11_FusionGene/Merge/fusion.gene.txt -o ${outdir}/Result/11_FusionGene/Merge/fusion.gene.xlsx

##12
write_excel.pl -i  ${outdir}/09_Expression/transcript.fpkm.xls -o ${outdir}/Result/12_Expression/transcript.fpkm.xlsx
write_excel.pl -i  ${outdir}/09_Expression/transcript.reads_counts.xls -o ${outdir}/Result/12_Expression/transcript.reads_counts.xlsx
cp ${outdir}/09_Expression/Picture/cor_pearson.* ${outdir}/09_Expression/Picture/densit* ${outdir}/09_Expression/Picture/PCA.* ${outdir}/09_Expression/Picture/violin_plot.p* ${outdir}/Result/12_Expression/
