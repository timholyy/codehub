outdir=$1
mRNA_group=$2
mRNA_contrast=$3

less ${outdir}/09_Expression/transcript.reads_counts.xls| sed '1,1s/^/Gene_ID/' > ${outdir}/10_DEG/reads_count
less ${outdir}/09_Expression/transcript.fpkm.xls| sed '1,1s/^/Gene_ID/' > ${outdir}/10_DEG/fpkm
perl $SCRIPTMANAGER_LIB/DE/runDESeq/runDESeq.pl -i ${outdir}/10_DEG/reads_count -g ${mRNA_group} -c ${mRNA_contrast} -o ${outdir}/10_DEG/DESeq
DESeq_file=`ls -d ${outdir}/10_DEG/DESeq/reads_count.*|xargs`
perl $SCRIPTMANAGER_LIB/DE/DEG_stat/DEG_stat.pl -o ${outdir}/10_DEG/ -log2FC 1 -Pval 0.05 ${DESeq_file}

#V_MA
mkdir ${outdir}/10_DEG/volcano_MA
ls -d ${outdir}/10_DEG/DESeq/reads_count.*|awk -F"." '{print $2"\t"$0}' > ${outdir}/10_DEG/files
Rscript $SCRIPTMANAGER_LIB/DE/volcano_MA/volcano_MA.r ${outdir}/10_DEG/files ${outdir}/10_DEG/volcano_MA

#heatmap
mkdir ${outdir}/10_DEG/heatmap
perl $SCRIPTMANAGER_LIB/DE/run_heatmap/run_heatmap.pl -g ${mRNA_group} -fpkm ${outdir}/10_DEG/fpkm -o ${outdir}/10_DEG/heatmap -log2fc 1 -pval 0.05 ${DESeq_file}
