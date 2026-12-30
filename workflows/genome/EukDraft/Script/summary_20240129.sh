
name=$1
#cd 8_Annotation
#perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/make_annotation_fugi.pl  1_NR/*.blastnr_fmt0.result.xls 2_eggNOG/*.KOG_annotations.xls 3_KEGG/*.kegg.xls 4_SwissProt/*.swiss_fmt0.result.xls 5_GO/*.GO_annotation.xls 7_TCDB/tcdb.xls 8_Pfam/pfam.xls 9_PHI/phi.xls 6_P450/*.p450.result.xls ../5_FunctionalElements/10_Final_result/*.protein_final.faa >summary.xls
#cd ../
perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/make_annotation_fugi_all_20240129.pl 6_SubSystem/1_CAZy/*.cazy.parse.anno.xls 6_SubSystem/2_CARD/*.results 6_SubSystem/3_DFVF/dfvf.xls 7_SubcellularLocations/1_Signal/signalp.xls  7_SubcellularLocations/2_Tmhmm/tmhmm_final.txt 7_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls 7_SubcellularLocations/4_TargetP/*protein_final_summary.targetp2 7_SubcellularLocations/6_T3SS/T3SS.txt 8_Annotation/1_NR/*.blastnr_fmt0.result.xls 8_Annotation/2_eggNOG/*.KOG_annotations.xls 8_Annotation/3_KEGG/*.kegg.xls 8_Annotation/4_SwissProt/*.swiss_fmt0.result.xls 8_Annotation/5_GO/*.GO_annotation.xls 8_Annotation/6_P450/*p450.result.xls 8_Annotation/7_TCDB/tcdb.xls 8_Annotation/8_Pfam/pfam.xls 8_Annotation/9_PHI/phi.xls 8_Annotation/10_MEROPS/*MEROPS.xls 7_SubcellularLocations/7_EffectorP/EffectorP.xls   5_FunctionalElements/10_Final_result/*.protein_final.faa >${name}.summary.xls
sed -i "s/#//g" ${name}.summary.xls
touch summary.done
touch ${name}.summary.png

Rscript /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/geneorfsummary_20240129.r ${name}.summary.xls ${name}.summary

