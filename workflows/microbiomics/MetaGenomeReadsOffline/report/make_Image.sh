MetaGenomeOFF=/PERSONALBIO/work/microbio/m00/software/pipline/MetaGenomeOffline
## 2.1 img
sample=`head -n 2  group.tsv |sed 1d |cut -f1`
cp ../2.1_quality_control/2.1.2_Fastp/${sample}_qc.png    img/1.1.2_baseQuality.png
cp ../2.1_quality_control/2.1.2_Fastp/${sample}_error.png img/1.1.3_baseErrorRate.png
cp ../2.1_quality_control/2.1.2_Fastp/${sample}_base.png  img/1.1.4_baseContent.png
Rscript ${MetaGenomeOFF}/Taxa_Count.R 1_seqsProcess/1.2_reads2TaxonAnno/1.2.1_TaxonAnnoByRead/taxAnnoStat_abs.tsv 1_seqsProcess/1.2_reads2TaxonAnno/1.2.1_TaxonAnnoByRead/taxAnnoStat
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/1.2.1_taxAnnoStat.png 1_seqsProcess/1.2_reads2TaxonAnno/1.2.1_TaxonAnnoByRead/taxAnnoStat.pdf
Rscript ${MetaGenomeOFF}/1.3.3_nrGeneset.R
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/1.3.3_nrGeneset.png 1_seqsProcess/1.3_assemblyAndPrediction/1.3.3_nrGeneSet/gene_length.pdf
Rscript ${MetaGenomeOFF}/1.4.2_Abundance_boxplot.R
Rscript ${MetaGenomeOFF}/Taxa_Count.R 1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.1_TaxonAnnoByGenes/taxAnnoStat_abs.tsv 1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.1_TaxonAnnoByGenes/taxAnnoStat
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/1.5.1_taxAnnoStat.png 1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.1_TaxonAnnoByGenes/taxAnnoStat.pdf

## 2.2 img
cp reads/2_taxAnalysis/2.1_taxComp/2.1.1_taxBarplot/taxa_summary_species_RC.png ./img/2.1.1_taxa_summary_species_RC.png
cp reads/2_taxAnalysis/2.1_taxComp/2.1.2_taxKrona/krona_RC.html ./img/2.1.2_krona_RC.html
cp reads/2_taxAnalysis/2.1_taxComp/2.1.3_taxCircos/Circos_RC.png ./img/2.1.3_Circos_RC.png
cp reads/2_taxAnalysis/2.1_taxComp/2.1.4_taxHeatMap/heatmap.species_RC.png ./img/2.1.4_heatmap.species_RC.png
cp reads/2_taxAnalysis/2.2_alphaDiv/2.2.1_alphaIndex/alpha_boxplot.png ./img/2.2.1_alpha_boxplot.png
cp reads/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction/alpha_rarefaction_plots/* img/ -r
mv img/index.html ./img/2.2.2_rarefaction.html
#![物种累积曲线](./img/2.2.3_specaccum.png)
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/2.2.4_rabund.png reads/2_taxAnalysis/2.2_alphaDiv/2.2.4_rabund/rabund.pdf

## 2.3 img
cp reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.1_taxPCA/PCA.ellipse.png img/2.3.1_PCA.ellipse.png 
cp reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.2_taxPCoA/PCoA.bray_curtis.ellipse.png img/2.3.2_PCoA.ellipse.png 
cp reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.3_taxNMDS/nmds.bray_curtis.ellipse.png img/2.3.3_nmds.ellipse.png 
cp reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.4_taxhclust/hclust_tre.png img/2.3.4_hclust_tre.png

## 2.4 img
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/2.4.1_Venn_plot.png reads/2_taxAnalysis/2.4_taxDiff/2.4.1_taxVenn/Venn_plot.pdf
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/2.4.1_Flower_plot.png reads/2_taxAnalysis/2.4_taxDiff/2.4.1_taxVenn/Flower_plot.pdf
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat/DiffStat.png img/2.4.2_DiffStat.png
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/2.4.3_heatmap_taxDiff.png reads/2_taxAnalysis/2.4_taxDiff/2.4.3_taxDiffHeatMap/heatmap_taxDiff.pdf
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.4_taxLEfSe/lefse_effect_size_rank.png img/2.4.4_lefse_effect_size_rank.png
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.4_taxLEfSe/lefse_effect_size_rank.png img/2.4.4_lefse_effect_size_rank.png
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.4_taxLEfSe/lefse_cladogram.png        img/2.4.4_lefse_cladogram.png
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.5_taxPLSDA/PLSDA.ellipse.png          img/2.4.5_PLSDA.ellipse.png
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF/feature_importance.png        img/2.4.6_feature_importance.png

## 2.5 img
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/2.5.1_createNet.png reads/2_taxAnalysis/2.5_network/2.5.1_createNet/RMT.pdf
cp reads/2_taxAnalysis/2.5_network/2.5.2_visualizeNet/network.png img/2.5.2_network.png
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/2.5.4_Degree_plot.png reads/2_taxAnalysis/2.5_network/2.5.4_degreeDistr/Degree_plot.pdf
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/2.5.5_ZiPi_plot.png reads/2_taxAnalysis/2.5_network/2.5.5_zipiPage/ZiPi_plot.pdf

## 3.1 img
cp genes/3_funcAnalysis/3.1_funcComp/3.1.1_funcCompStat/KEGG/KO_TPM_summary.png img/3.1.1_KEGG_KO_TPM_summary.png
cp genes/3_funcAnalysis/3.1_funcComp/3.1.2_funcCircos/KEGG_L1/Circos.png img/3.1.2_circos.png
cp genes/3_funcAnalysis/3.1_funcComp/3.1.3_funcHeatMap/KEGG_KO/heatmap.png img/3.1.3_funcHeatMap.png

## 3.2 img
cp genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA/KEGG_KO/PCA_TPM.ellipse.png img/3.2.1_PCA_KEGG_KO.png
cp genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA/KEGG_KO/PCoA_RC_bray_curtis.ellipse.png img/3.2.2_PCoA_KEGG_KO.png
cp genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS/KEGG_KO/nmds_RC_bray_curtis.ellipse.png img/3.2.3_NMDS_KEGG_KO.png
cp genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.4_funcHclust/KEGG_L2_RC_bray_curtis_hclust_tre.png img/3.2.4_hclust_tre.png

## 3.3 img
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/3.3.1_Venn_plot.png genes/3_funcAnalysis/3.3_funcDiff/3.3.1_funcVenn/KEGG_KO_Venn_plot.pdf
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/3.3.1_Flower_plot.png genes/3_funcAnalysis/3.3_funcDiff/3.3.1_funcVenn/KEGG_KO_Flower_plot.pdf
cp genes/3_funcAnalysis/3.3_funcDiff/3.3.2_funcDiffStat/KEGG_KO_RC_DiffStat.png img/3.3.2_DiffStat.png
gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/3.3.3_heatmap_taxDiff.png genes/3_funcAnalysis/3.3_funcDiff/3.3.3_funcDiffHeatMap/KEGG_KO_RC_heatmap_taxDiff.pdf
cp genes/3_funcAnalysis/3.3_funcDiff/3.3.4_funcLEfSe/lefse_effect_size_rank.png img/3.3.4_lefse_effect_size_rank.png
cp genes/3_funcAnalysis/3.3_funcDiff/3.3.4_funcLEfSe/lefse_cladogram.png img/3.3.4_lefse_cladogram.png
cp genes/3_funcAnalysis/3.3_funcDiff/3.3.5_funcPLSDA/KEGG_KO/PLSDA.ellipse.png img/3.3.5_PLSDA_KEGG_KO.png
cp genes/3_funcAnalysis/3.3_funcDiff/3.3.6_funcRF/KEGG_KO/feature_importance.png img/3.3.6_feature_KEGG_KO_importance.png

## 3.3 img
ls genes/3_funcAnalysis/3.4_psnlAnalysis/3.4.1_keggMap/*.png |xargs -i cp {} img/3.4.1_pathview.multi.png

## 4 img
cp genes/4_taxFuncCorr/4.1_corrAnalysis/4.1.1_procrustes/KEGG_KO/procrustes_plot.png img/4.1.1_procrustes_plot.png 
cp genes/4_taxFuncCorr/4.1_corrAnalysis/4.1.2_linearRegression/KEGG_KO/linearRegression_plot.png img/4.1.2_linearRegression_plot.png
ls genes/4_taxFuncCorr/4.2_contriAnalysis/4.2.1_taxContribution/*png |xargs -i cp {} img/4.2.1_taxContribution.png
