#!/bin/bash
#SBATCH -J cellphonedb
#SBATCH -e cellphonedb.err
#SBATCH -o cellphonedb.out



source /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/conda/bin/activate /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/conda/envs/cpdb

cellphonedb method statistical_analysis \
	brca1.seurat.cluster.tsv \
	brac1_gene_bar.tsv \
	--iterations 1000 --threshold 0.1 --pvalue 0.05 --output-format tsv \
	--output-path ./  && \
Rscript plot_cellphonedb.R \
	--means-path ./means.tsv \
	--pvalues-path ./pvalues.tsv \
	--clusters-path ./brca1.seurat.cluster.tsv \
	--outdir ./test_sp \
	--sample brca1 -t 0.05
