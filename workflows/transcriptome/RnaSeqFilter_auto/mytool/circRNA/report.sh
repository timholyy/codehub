cp circRNA_Expression/Picture/violin_plot.pdf circRNA_Expression/circRNA.boxplot.pdf
cp circRNA_Expression/Picture/violin_plot.png circRNA_Expression/circRNA.boxplot.png
cp circRNA_Expression/Picture/density.p* circRNA_Expression/
rename fpkm_distribution TPM_distribution circRNA_Expression/Picture/*
cp circRNA_Expression/Picture/*TPM_distribution* circRNA_Expression/

perl  /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/DE/DEG_stat/DEG_stat.pl -o circRNA_DESeq/ circRNA_DESeq/DESeq/circRNA.exp.*
rename DESeq.DOWN DOWN circRNA_DESeq/DESeq_Results/*
rename DESeq.UP UP circRNA_DESeq/DESeq_Results/*
rename .txt .xls circRNA_DESeq/DESeq_Results/*
cp circRNA_DESeq/DESeq/circRNA.exp.*results circRNA_DESeq/DESeq_Results/
cp circRNA_DESeq/DESeq_Results/*DE_results circRNA_DESeq/
cp circRNA_DESeq/tmp_DESeq/DEG_count.txt circRNA_DESeq/DESeq_Results/DEG_stat.txt
cp circRNA_DESeq/tmp_DESeq/DEG_count.txt circRNA_DESeq/
cp circRNA_DESeq/tmp_DESeq/DEG_count.txt circRNA_DESeq/DESeq_Results/DEG_count.txt

Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/DE/matrix_DEGs/matrix_DEGs.r -i circRNA_DESeq/tmp_contrast_dir/DESeq_file -o circRNA_DESeq/Venn/
#cp circRNA_DESeq/Venn/*venn.pdf circRNA_DESeq/Venn/venn.pdf
#cp circRNA_DESeq/Venn/*venn.png circRNA_DESeq/Venn/venn.png
#cp circRNA_DESeq/Venn/venn* circRNA_DESeq/

cp circRNA_Expression/circRNA.Length.pdf circRNA_Expression/RNA_Length.pdf
cp circRNA_Expression/circRNA.Length.png circRNA_Expression/RNA_Length.png

cp circRNA_Expression/density.pdf circRNA_Expression/circRNA.TPM.xls.TPM.density.pdf
cp circRNA_Expression/density.png circRNA_Expression/circRNA.TPM.xls.TPM.density.png

cp circRNA_Expression/Picture/cor_pearson.pdf circRNA_Expression/sample_cor_matrix.pdf
cp circRNA_Expression/Picture/cor_pearson.png circRNA_Expression/sample_cor_matrix.png

cp circRNA_Expression/Picture/PCA.p* circRNA_Expression
cp circRNA_DESeq/V_MA/*Volcano.* circRNA_DESeq
cp circRNA_DESeq/V_MA/*MA.* circRNA_DESeq

rename top10 classic_10_all circRNA_mRNA/Enrichment/*/topGO*
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/circRNA/rename_circRNA_keggrich.sh circRNA_mRNA/Enrichment/
mv circRNA_miRNA/miRNA_target.txt.gz circRNA_miRNA/target_gene.txt.gz

ls circRNA_DESeq/Venn/*venn.pdf|head -1|awk '{print "cp "$0" circRNA_DESeq/Venn/venn.pdf"}'|sh
ls circRNA_DESeq/Venn/*venn.png|head -1|awk '{print "cp "$0" circRNA_DESeq/Venn/venn.png"}'|sh
cp circRNA_DESeq/Venn/venn* circRNA_DESeq/

ls 02_Filter/FastQC|awk '{print "cp 02_Filter/FastQC/"$0"/Images/*.png 02_Filter/FastQC/"$0}'|sh

sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/circRNA/rename.heatmap.sh circRNA_DESeq/Heatmap/ circRNA_DESeq/