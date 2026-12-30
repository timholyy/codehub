

cp -r /PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe_ATAC/stdpipe_ATAC.v1/Report  .

/PERSONALBIO/work/singlecell/s00/software/miniconda3/envs/stdpipe/bin/perl \
    /PERSONALBIO/work/singlecell/s00/software/script/1.source/10x_webSummary.pl \
    -i /PERSONALBIO/work/singlecell/s05/proj_doing/atac/2023.11/PN20230703026/SPPA2023114347 -o summary/02_cellranger
cp summary/02_cellranger/table*txt Report/table/
cp summary/03_QC_Filter/cells_filter_stat.xls Report/table/table4.txt
cp summary/03_QC_Filter/cells_qc_filter.png pictures/signac/cells_qc_filter.png
cp summary/03_QC_Filter/TSS_enrichment_score.png pictures/signac/peaks_enrich_score.png
cp summary/03_QC_Filter/nuleosomeSignal_fragmentLengthHistogram.png pictures/signac/nucl_signal.png
cp summary/04_Cluster/cluster_number.png ictures/signac/cluster_number.png
cp summary/04_Cluster/cluster_umap.png pictures/signac/umap.png
cp summary/04_Cluster/cluster_tsne.png pictures/signac/tsne.png
cp summary/04_Cluster/.png pictures/signac/marker_number.png
cp summary/ 
cp summary/ cluster_special_peaks.xls table/table5.txt
cp summary/ allpeaks_top4_vilion.png pictures/signac/top4_peaks.png
cp summary/ allpeaks_top4_cell_exp_distribution.png pictures/signac/top4_peaks_umap.png
cp summary/ cluster_0/topcoveragePlot.png pictures/signac/top4_peaks_region.png
cp summary/ cluster_0/cluster_0_peaks_closetGene.xls table/table6.txt
cp summary/ cluster_0/enrichment/GO_enrichment.xls table/table7.txt
cp summary/ cluster_0/enrichment/GO_enrichment_pvalue_barplot.png pictures/signac/top_gene_goenrich.png
cp summary/ cluster_0/enrichment/GO.richfactor.png pictures/signac/top_gene_goenrich_dot.png
cp summary/ cluster_0/enrichment/KEGG_enrichment.xls table/table8.txt
cp summary/ cluster_0/enrichment/KEGG_enrichment_pvalue_barplot.png pictures/signac/top_gene_keggenrich.png
cp summary/ cluster_0/enrichment/KEGG.richfactor.png pictures/signac/top_gene_keggenrich_dot.png
cp summary/ cluster_0/enrichment/Reactome_enrichment.xls table/table9.txt
cp summary/ cluster_0/enrichment/Reactome_enrichment_pvalue_barplot.png pictures/signac/top_gene_reactome.png
cp summary/ cluster_0/cluster_0_enriched.motifs.xls.xls table/table10.txt
cp summary/ cluster_0/top4_enrichedMotif.png pictures/signac/peaks_motif.png
cp summary/ table/table11.txt
cp summary/ pictures/signac/diff_peaks_vilion.png
