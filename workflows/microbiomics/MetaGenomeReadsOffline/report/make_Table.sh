MetaGenomeOFF=/PERSONALBIO/work/microbio/m00/software/pipline/MetaGenomeOffline
m=`cut -f3 group.tsv |head -n 1`
#1.1 table
cp 1_seqsProcess/1.1_dataQC/1.1.1_qcSummary/baseInfo.tsv table/1.1.1_baseInfo.tsv
cp 1_seqsProcess/1.1_dataQC/1.1.1_qcSummary/cleanData.tsv table/1.1.1_cleanData.tsv
cp 1_seqsProcess/1.1_dataQC/1.1.1_qcSummary/qcSummary.tsv table/1.1.1_qcSummary.tsv
cp 1_seqsProcess/1.1_dataQC/1.1.5_nonTargetReadsRM/targetSummary.tsv table/1.1.5_targetSummary.tsv

#1.2 table
cp 1_seqsProcess/1.2_reads2TaxonAnno/1.2.1_TaxonAnnoByRead/taxAnnoStat_abs.tsv table/1.2.1_taxAnnoStat_abs.tsv
head -n 101 1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads/taxa_table_species_RC.tsv >table/1.2.2_taxa_table_species_RC.tsv

#1.34 table
cp 1_seqsProcess/1.3_assemblyAndPrediction/1.3.1_assemblyStat/assemblySataBySample.xls table/1.3.1_assemblySataBySample.tsv
cp 1_seqsProcess/1.3_assemblyAndPrediction/1.3.1_assemblyStat/assemblySataByUnmapped.xls table/1.3.1_assemblySataByUnmapped.tsv
cp 1_seqsProcess/1.3_assemblyAndPrediction/1.3.2_genePredict/genePredictStat.xls table/1.3.2_genePredictStat.tsv
cp 1_seqsProcess/1.3_assemblyAndPrediction/1.3.3_nrGeneSet/nrGeneSetStat.xls table/1.3.3_nrGeneSetStat.tsv
cp 1_seqsProcess/1.4_geneAbdCalculation/1.4.1_readsMapping/mappingStats.tsv table/1.4.1_mappingStats.tsv

#1.5 table
cp 1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.1_TaxonAnnoByGenes/taxAnnoStat_abs.tsv table/1.5.1_taxAnnoStat_abs.tsv
cp 1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.1_TaxonAnnoByGenes/taxAnnoStat_rel.tsv table/1.5.1_taxAnnoStat_rel.tsv
head -n 101 1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes/taxa_table_species_RC.tsv > table/1.5.2_taxa_table_species_RC.tsv
cp 1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.3_FuncAnnoByGenes/funcAnnoStat_abs.tsv table/1.5.3_funcAnnoStat_abs.tsv
cp 1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.3_FuncAnnoByGenes/funcAnnoStat_rel.tsv table/1.5.3_funcAnnoStat_rel.tsv
cp 1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes/CARD_AMRgeneFamily_TPM.tsv table/1.5.4_CARD_AMRgeneFamily_TPM.tsv

#2.1 table
cp reads/2_taxAnalysis/2.1_taxComp/2.1.1_taxBarplot/taxa_summary_species_RC.tsv table/2.1.1_taxa_summary_species_RC.tsv

#2.2 table
cp reads/2_taxAnalysis/2.2_alphaDiv/2.2.1_alphaIndex/index.xls table/2.2.1_index.tsv

#2.3 table
paste <(cut -f3 group.tsv ) <(sed '1s/^/Samples\t/' reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.1_taxPCA/PCA.samples.score.txt|cut -f1-4) |awk -F "\t" '{print $2"\t"$1"\t"$3"\t"$4"\t"$5}' > table/2.3.1_taxPCA.tsv
cat reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.2_taxPCoA/PCoA.bray_curtis.xls|sed '1s/$/\t'"${m}"'/' |awk -F "\t" '{print $1"\t"$5"\t"$2"\t"$3"\t"$4}' > table/2.3.2_taxPCoA.tsv
sed '1s/^/Samples\t'"${m}"'\tPC1\tPC2\tPC3\n/'  reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.3_taxNMDS/nmds.bray_curtis.data.xls > table/2.2.3_nmds.tsv
cp reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.5_taxgroupDiff/taxGroupDiff_bray_curtis_adonis.tsv table/2.3.5_adonis.tsv
cp reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.5_taxgroupDiff/taxGroupDiff_bray_curtis_anosim.tsv table/2.3.5_anosim.tsv
cp reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.5_taxgroupDiff/taxGroupDiff_bray_curtis_permdisp.tsv table/2.3.5_permdisp.tsv

#2.4 table
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat/P.value.xls table/2.4.2_P.value.tsv
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat/posthoc_test-P.value.xls table/2.4.2_posthoc_test-P.value.tsv
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat/Normality_P.value.xls table/2.4.2_Normality_P.value.tsv
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat/bartlett_P.value.xls table/2.4.2_bartlett_P.value.tsv
cp reads/2_taxAnalysis/2.4_taxDiff/2.4.4_taxLEfSe/lefse_results.xls table/2.4.4_lefse_results.tsv
sed '1s/^/Samples\t/' reads/2_taxAnalysis/2.4_taxDiff/2.4.5_taxPLSDA/PLSDA.txt |awk -F "\t" '{print $1"\t"$5"\t"$2"\t"$3"\t"$4}' > table/2.4.5_PLSDA.tsv
sed '1s/^/Samples\t/' reads/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF/importance.txt > table/2.4.6_importance.tsv

#2.5 table
cp reads/2_taxAnalysis/2.5_network/2.5.3_topoIndex/Network_node_topology_list.txt table/2.5.3_Network_node_topology_list.tsv
cp reads/2_taxAnalysis/2.5_network/2.5.3_topoIndex/Network_topology_list.txt table/2.5.3_Network_topology_list.tsv
cp reads/2_taxAnalysis/2.5_network/2.5.3_topoIndex/subNetwork_topology_list.txt table/2.5.3_subNetwork_topology_list.tsv

#3.1 table
cp genes/3_funcAnalysis/3.1_funcComp/3.1.1_funcCompStat/KEGG/KO_TPM_summary.tsv table/3.1.1_KEGG_KO_TPM_summary.tsv
#3.2 table
paste <(cut -f3 group.tsv ) <(sed '1s/^/Samples\t/' genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA/KEGG_KO/PCA_TPM.samples.score.txt|cut -f1-4) |awk -F "\t" '{print $2"\t"$1"\t"$3"\t"$4"\t"$5}' > table/3.2.1_PCA_KEGG_KO.tsv
cat genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA/KEGG_KO/PCoA_RC_bray_curtis.xls|sed '1s/$/\t'"${m}"'/' |awk -F "\t" '{print $1"\t"$5"\t"$2"\t"$3"\t"$4}' > table/3.2.2_PCoA_KEGG_KO.tsv
sed '1s/^/Samples\t'"${m}"'\tPC1\tPC2\tPC3\n/'  genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS/KEGG_KO/nmds_RC_bray_curtis.data.xls > table/3.2.3_NMDS_KEGG_KO.tsv
cp genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.5_funcGroupDiff/funcGroupDiff_KEGG_KO_bray_curtis_adonis.tsv table/3.2.4_adonis.tsv
cp genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.5_funcGroupDiff/funcGroupDiff_KEGG_KO_bray_curtis_anosim.tsv table/3.2.4_adosim.tsv
cp genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.5_funcGroupDiff/funcGroupDiff_KEGG_KO_bray_curtis_permdisp.tsv table/3.2.4_permdisp.tsv
#3.3 table
cp genes/3_funcAnalysis/3.3_funcDiff/3.3.2_funcDiffStat/KEGG_KO_RC_P.value.xls table/3.3.2_P.value.tsv
cp genes/3_funcAnalysis/3.3_funcDiff/3.3.2_funcDiffStat/KEGG_KO_RC_posthoc_test-P.value.xls table/3.3.2_posthoc_test-P.value.tsv
cp genes/3_funcAnalysis/3.3_funcDiff/3.3.2_funcDiffStat/KEGG_KO_RC_Normality_P.value.xls table/3.3.2_Normality_P.value.tsv
cp genes/3_funcAnalysis/3.3_funcDiff/3.3.2_funcDiffStat/KEGG_KO_RC_bartlett_P.value.xls table/3.3.2_bartlett_P.value.tsv
cp genes/3_funcAnalysis/3.3_funcDiff/3.3.4_funcLEfSe/lefse_results.xls table/3.3.4_lefse_results.tsv
sed '1s/^/Samples\t/' genes/3_funcAnalysis/3.3_funcDiff/3.3.5_funcPLSDA/KEGG_KO/PLSDA.txt |awk -F "\t" '{print $1"\t"$5"\t"$2"\t"$3"\t"$4}' > table/3.3.5_PLSDA_KEGG_KO.tsv
sed '1s/^/Samples\t/' genes/3_funcAnalysis/3.3_funcDiff/3.3.6_funcRF/KEGG_KO/importance.txt > table/3.3.6_KEGG_KO_importance.tsv

#4 table
cp genes/4_taxFuncCorr/4.1_corrAnalysis/4.1.1_procrustes/KEGG_KO/procrustes_test.tsv table/4.1.1_procrustes_test.tsv
cp genes/4_taxFuncCorr/4.1_corrAnalysis/4.1.2_linearRegression/KEGG_KO/linearRegression_index.tsv table/4.1.2_index.tsv
cp genes/4_taxFuncCorr/4.2_contriAnalysis/4.2.1_taxContribution/data.tsv table/4.2.1_taxContribution.tsv
