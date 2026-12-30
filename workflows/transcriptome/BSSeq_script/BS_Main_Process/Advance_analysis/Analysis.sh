#甲基化区域覆盖度统计和水平分布
#Step1 cx.txt to bed 格式
Bin=/PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/Advance_analysis
sh sortCx2bed.sh sort_cx/F5_B10_1_sorted.cx.txt > area_coverage/F5_B10_1.cx.txt

intersect_sh.sh
python3 /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/Advance_analysis/mC_area_coverage.py  -c area_coverage/F1_B10_1.cx.txt -b GTF/CDS.bed -p F1_B10_1 -o area_coverage
##对区域内所有的胞嘧啶位点进行统计，包括甲基化位点，有甲基化覆盖的位点，发生甲基化的位点
#同时计算了CG.CHG.CHH 甲基化水平
合并所有结果
cat *coverage.txt|sed '1p;/Sample/d'|cut -f1,2,14- > mC_coverage.txt
cat *level.txt |sed '1p;/Sample/d'|cut -f1,2,6- > mC_level.txt

Rscript /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/Advance_analysis/mC_region_coverage.R -c mC_coverage.txt -o ./
Rscript /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/Advance_analysis/mC_region_level.R -c mC_level.txt -o ./


##不同区域甲基化水平分布
perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/Advance_analysis/genomic_region_methyl_bin2.pl -CX_bed area_coverage/F1_B10_1_CDS.bed -o area_methyl_level/F1_B10_1.CDS_bin.txt
#perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/Advance_analysis/genomic_region_methyl_bin3.pl -CX F1_CK_1.cx.txt -bed ../../05_DMR_Analysis/DMR_result/DMR_region.bed -bin 1 -o  area_methyl_level/F1_B10_1.CDS_bin.txt
### 这个脚本是针对那五个区域进行分析的，写死了待优化
/PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/Advance_analysis/merge_meth_bin.pl -i /PERSONALBIO1/R_Report/Transcriptome/T10/2022/Jun/YFnj20212905/TPA2022061304/TPL202204119/area_methyl_level -o ./result.txt

Rscript area_methyl_level_bin.R 
#按组进行画图#结果后面加group信息
Rscript area_methyl_level_group_bin.R


##全基因组发生甲基化区域统计
Rscript /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/Advance_analysis/WGBS_methyl_happen_level.R  -c  03_Methylation/Sorted/F1_B10_1_sorted.cx.txt -p F1_B10_1 -o WGBS_methyl_level/



