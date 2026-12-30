#!/usr/bin/env bash
## 首先提供数据是否去宿主 是否去核糖体RNA

## 宏基因组还是宏转录组
### 宏基因组 不去宿主   rRNA = 0 && RM_HOST = 0 [default]
### 宏基因组 去宿主     rRNA = 0 && RM_HOST = 1
### 宏转录组 不去宿主   rRNA = 1 && RM_HOST = 0
### 宏转录组 去宿主     rRNA = 1 && RM_HOST = 1
help_func(){
    echo "*************************************"
    echo "Usage:"
    echo "bash metagenome_flow.sh [-t] [-g]"
    echo "*************************************"
    echo "Description:"
    echo "-t, report of metatranscriptome"
    echo "-g, with host"
    exit 1
}

rRNA=0
RM_HOST=0
# params
while getopts 'hHtg' OPT; do
    case $OPT in
        t) rRNA=1;;
        g) RM_HOST=1;;
        h|H) help_func;;
        ?) help_func;;
    esac
done

## shanghai vs nanjing
place=$(echo `pwd` |cut -f2 -d"/")
if [ $place == "PERSONALBIO" ];then
    if [ `whoami | grep -c "^[a-z]"` -gt 0 ];then 
        echo "南京HPC" ;
        MetaGenomeDIR=/PERSONALBIO/work/microbio/m00/project/MetaGenome  ## git 远程仓库位置
        MetaGenomeOFF=/PERSONALBIO/work/microbio/m00/software/pipline/MetaGenomeOffline ## 线下conf位置
        pipline_path=${MetaGenomeDIR}/createDataSet/        ## 绘图流程脚本路径
        keggdb_path=${MetaGenomeDIR}/database/metagenome/kegg_pathway ## 3.4.1 keggmap files
        KO2PWY_path=${MetaGenomeDIR}/database/metagenome/KEGG_ko2KO/KEGG_pathways_to_KO.tsv ## 4.2.1 pathways_to_KO file
        ## 绘图环境
        miniconda_py=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/bin
        python_env=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/envs/Python3.7
        miniconda_r=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/bin
        r36_env=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/envs/R3.6.1
        qiime2_23_2=/PERSONALBIO/work/microbio/m00/software/biosoftware/miniconda3/envs/qiime2-2023.2
    else
        echo "上海HPC" ;
        MetaGenomeDIR=/PERSONALBIO/Work/Rd/Rd01/MetaGenome  ## git 远程仓库位置
        pipline_path=${MetaGenomeDIR}/createDataSet/        ## 绘图流程脚本路径
        keggdb_path=${MetaGenomeDIR}/database/metagenome/kegg_pathway ## 3.4.1 keggmap files
        KO2PWY_path=${MetaGenomeDIR}/database/metagenome/KEGG_ko2KO/KEGG_pathways_to_KO.tsv ## 4.2.1 pathways_to_KO file
        ## 绘图环境
        miniconda_py=/PERSONALBIO/Publicsoftware/miniconda2/bin
        python_env=/PERSONALBIO/Work/Rd/Rd01/.conda/envs/metadenovo_v2
        miniconda_r=/PERSONALBIO/Publicsoftware/miniconda2/bin
        r36_env=/PERSONALBIO/Work/Mb/Mb07/.conda/envs/R3.6
    fi
elif [ $place == "Business" ];then
    MetaGenomeDIR=/Business/psn_company/mb03/MetaGenome  ## git 远程仓库位置
    pipline_path=${MetaGenomeDIR}/createDataSet/         ## 绘图流程脚本路径
    keggdb_path=${MetaGenomeDIR}/database/metagenome/kegg_pathway  ## 3.4.1 keggmap files
    KO2PWY_path=${MetaGenomeDIR}/database/metagenome/KEGG_ko2KO/KEGG_pathways_to_KO.tsv ## 4.2.1 pathways_to_KO file
    ## 绘图环境
    miniconda_py=/Business/psn_company/mb03/local/miniconda3/bin
    python_env=/Business/psn_company/mb03/local/miniconda3/envs/metadenovo_v2
    # miniconda_r=/Business/psn_company/Publicsoftware/PKG/miniconda3/bin
    # r36_env=/Business/psn_company/Publicsoftware/PKG/miniconda3/envs/R3.6
    miniconda_r=/Business/psn_company/mb03/local/miniconda3/bin
    r36_env=/Business/psn_company/mb03/local/miniconda3/envs/R3.6
else
    echo "无法判断你是在南京还是在上海集群";exit
fi

# cd projectDIR
cut -f1,2 group.tsv |sed 1d > name
## 复制 overview 文件
#mkdir -p overview/
#cp /PERSONALBIO/work/microbio/m00/project/MetaGenome/0_projOverview/output/* overview/
### 重新生成 sampleInfo.tsv 文件
echo -e "SampleID\tSampleName\tR1\tR2" > sampleInfo.tsv
for sample in `cut -f1 name`;
do
    R1=`ls ../1_rawdata/$sample*R1.fq.gz|sed 's/.*\///'`
    R2=`ls ../1_rawdata/$sample*R2.fq.gz|sed 's/.*\///'`
    echo -e $sample"\t"$sample"\t"$R1"\t"$R2 >> sampleInfo.tsv
done
mv sampleInfo.tsv overview/

## 重新生成 projInfo.tsv
contract_id=`pwd | sed "s/.*\/\(.*\/.*\/.*\)/\1/" | cut -d"/" -f1`
project_id=`pwd | sed "s/.*\/\(.*\/.*\/.*\)/\1/" | cut -d"/" -f2`
time=`date '+%Y-%m-%d %H:%M:%S'`

sed -i "s/MbDemoMetaG/$contract_id/; s/MbPLDemoMetaG/$project_id/; s/2022-09-13 22:27:00/$time/" overview/projInfo.tsv

## 创建3个用于存放结果的文件夹 1_seqsProcess genes reads
mkdir -p genes reads


#############################################################################################################################
# 1_seqsProcess
#############################################################################################################################

## 1.1_dataQC
seqsProcess_path=1_seqsProcess
### 1.1.1_qcSummary ###
mkdir -p ${seqsProcess_path}/1.1_dataQC/1.1.1_qcSummary
qcSummary=${seqsProcess_path}/1.1_dataQC/1.1.1_qcSummary
summary1_path=../2.1_quality_control/2.1.1_Rawdata_Summary
summary2_path=../2.1_quality_control/2.1.2_Fastp/

#### 文库信息表
echo -e "样本名\t插入片段文库\t测序平台\t测序模式" > ${qcSummary}/baseInfo.tsv
for sample in `cut -f1 name`;
do
    echo -e $sample"\tPE\tIllumina NovaSeq\tPaired-end, 2×150 bp" >> ${qcSummary}/baseInfo.tsv
done

#### 原始数据统计表
echo -e "样本名\t测得Reads总数\t测得碱基总数(bp)\tN (%)\tGC (%)\tQ20 (%)\tQ30 (%)" > ${qcSummary}/qcSummary.tsv
for sample in `cut -f1 name`;
do
    echo -e `sed 1d ${summary1_path}/${sample}_summary1.xls` | tr " " "\t" >> ${qcSummary}/qcSummary.tsv
done

#### 有效数据统计表
echo -e "样本名\t有效序列总数\t有效序列占比(%)\t有效序列碱基总数(bp)\t有效序列碱基数占比(%)" > ${qcSummary}/cleanData.tsv
for sample in `cut -f1 name`;
do
    echo -e `sed 1d  ${summary2_path}/${sample}_summary2.xls` | tr " " "\t" >> ${qcSummary}/cleanData.tsv
done

### 1.1.2_baseQuality ###
source $miniconda_py/deactivate
source $miniconda_py/activate $python_env

mkdir -p ${seqsProcess_path}/1.1_dataQC/1.1.2_baseQuality
base_path=../2.1_quality_control/2.1.2_Fastp/
baseQuality_path=${seqsProcess_path}/1.1_dataQC/1.1.2_baseQuality
python ${MetaGenomeDIR}/1_seqsProcess/1.1_dataQC/1.1.2_baseQuality/pre_input/df2json.py $base_path $baseQuality_path

### 1.1.3_baseErrorRate ###
mkdir -p ${seqsProcess_path}/1.1_dataQC/1.1.3_baseErrorRate
error_path=../2.1_quality_control/2.1.2_Fastp/
baseErrorRate_path=${seqsProcess_path}/1.1_dataQC/1.1.3_baseErrorRate
python ${MetaGenomeDIR}/1_seqsProcess/1.1_dataQC/1.1.3_baseErrorRate/pre_input/df2json.py $error_path $baseErrorRate_path

### 1.1.4_baseContent ###
mkdir -p ${seqsProcess_path}/1.1_dataQC/1.1.4_baseContent
content_path=../2.1_quality_control/2.1.2_Fastp/
baseContent_path=${seqsProcess_path}/1.1_dataQC/1.1.4_baseContent
python ${MetaGenomeDIR}/1_seqsProcess/1.1_dataQC/1.1.4_baseContent/pre_input/df2json.py $content_path $baseContent_path

### 1.1.5_nonTargetReadsRM
mkdir -p ${seqsProcess_path}/1.1_dataQC/1.1.5_nonTargetReadsRM
# ## 宏基因组还是宏转录组
# rRNA=0
# ## 是否去宿主
# RM_HOST=0
## 输出位置
nonTarget_path=${seqsProcess_path}/1.1_dataQC/1.1.5_nonTargetReadsRM
bash /PERSONALBIO/work/microbio/m00/software/pipline/MetaGenomeOffline/multitreat_split/nonTargetReadsRM.sh $rRNA $RM_HOST $nonTarget_path

echo " ------ 1.1 dataQC done ------ "
#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-

## 1.2_reads2TaxonAnno
source $miniconda_r/deactivate
source $miniconda_r/activate   $r36_env

### 1.2.1_TaxonAnnoByRead
# tmpPath <- "2.2_reads_annotation/2.2.2_taxa_table"
# outpath <- "1_seqsProcess/1.2_reads2TaxonAnno/1.2.1_TaxonAnnoByRead"
mkdir -p ${seqsProcess_path}/1.2_reads2TaxonAnno/1.2.1_TaxonAnnoByRead
Rscript /PERSONALBIO/work/microbio/m00/software/pipline/MetaGenomeOffline/multitreat_split/TaxonAnnoByReads_default.R

### 1.2.2_TaxonAbdByReads
# tmpPath <- "2.2_reads_annotation/2.2.2_taxa_table"
# outpath <- "1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
mkdir -p ${seqsProcess_path}/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads
Rscript /PERSONALBIO/work/microbio/m00/software/pipline/MetaGenomeOffline/multitreat_split/taxonAbdTable_default.R

echo " ------ 1.2 reads2TaxonAnno done ------ "

### 产生 1.3.3 / 1.4.2 / 1.5.2 / 1.5.4 相应的结果  mkdata2.R 同时依赖于 1.2.2的结果
#bash ${pipline_path}/mkdata.sh
#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-
### map 文件： 统一用treat.tsv 生成的 group_file 文件 ！！！
group_file=group.tsv
## 1.3_assemblyAndPrediction
### 1.3.1_assemblyStat
mkdir -p ${seqsProcess_path}/1.3_assemblyAndPrediction/1.3.1_assemblyStat
contig_path=../2.3_assembly/2.3.1_clean_reads_assembly
assemblyStat_path=${seqsProcess_path}/1.3_assemblyAndPrediction/1.3.1_assemblyStat
#### assemblySataBySample.xls
bash ${MetaGenomeDIR}/1_seqsProcess/1.3_assemblyAndPrediction/1.3.1_assemblyStat/pre_input/assemblyStat1.sh $contig_path $assemblyStat_path
#### assemblySataByUnmapped.xls
bash ${MetaGenomeDIR}/1_seqsProcess/1.3_assemblyAndPrediction/1.3.1_assemblyStat/pre_input/assemblyStat2.sh $contig_path $assemblyStat_path

### 1.3.2_genePredict
mkdir -p ${seqsProcess_path}/1.3_assemblyAndPrediction/1.3.2_genePredict
statPath=../2.4_function_annotation/2.4.1_gene_prediction
genePredict_path=${seqsProcess_path}/1.3_assemblyAndPrediction/1.3.2_genePredict
bash ${MetaGenomeDIR}/1_seqsProcess/1.3_assemblyAndPrediction/1.3.2_genePredict/pre_input/predictStat.sh $statPath $genePredict_path

### 1.3.3_nrGeneSet
mkdir -p ${seqsProcess_path}/1.3_assemblyAndPrediction/1.3.3_nrGeneSet
nrGeneSet_path=${seqsProcess_path}/1.3_assemblyAndPrediction/1.3.3_nrGeneSet
#### 统计表
nrSetStat=../2.4_function_annotation/2.4.2_non-redundant_proteins/genes_095_stat.xls
echo -e "Sample\tORFs\tTotal Length(bp)\tMin Length(bp)\tAverage Length(bp)\tMax Length(bp)\tGC Percent(%)\tIntegrity" > ${nrGeneSet_path}/nrGeneSetStat.xls
awk -v OFS="\t" 'NR>1{print $1,$4,$5,$6,$7,$8,$9,$10}' ${nrSetStat} >> ${nrGeneSet_path}/nrGeneSetStat.xls

#### 长度分布图 JSON
# bash pipline/mkdata.sh

echo " ------ 1.3 assemblyAndPrediction done ------ "
#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-

## 1.4_geneAbdCalculation
### 1.4.1_readsMapping
mkdir -p ${seqsProcess_path}/1.4_geneAbdCalculation/1.4.1_readsMapping
statPath=../2.6_gene_abundance
readsMapping_path=${seqsProcess_path}/1.4_geneAbdCalculation/1.4.1_readsMapping
bash ${MetaGenomeDIR}/1_seqsProcess/1.4_geneAbdCalculation/1.4.1_readsMapping/pre_input/readsMappingStat.sh $statPath $readsMapping_path

echo " ------ 1 seqsProcess done ------ "


taxAna_genes_path=genes/2_taxAnalysis
taxAna_reads_path=reads/2_taxAnalysis
### 2.1_taxComp 
#### 2.1.1_taxBarplot [genes]
mkdir -p ${taxAna_genes_path}/2.1_taxComp/2.1.1_taxBarplot
# group_file 
# indir <- "1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
# outdir <- genes/2_taxAnalysis/2.1_taxComp/2.1.1_taxBarplot
Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.1_taxBarplot/2.1.1_taxa_composition_analysis.R \
${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.1_taxBarplot/2.1.1_taxa_composition_analysis_default_genes.conf

#### 2.1.1_taxBarplot [reads]
mkdir -p ${taxAna_reads_path}/2.1_taxComp/2.1.1_taxBarplot
# indir <- "1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
# outdir <- reads/2_taxAnalysis/2.1_taxComp/2.1.1_taxBarplot
Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.1_taxBarplot/2.1.1_taxa_composition_analysis.R \
${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.1_taxBarplot/2.1.1_taxa_composition_analysis_default_reads.conf

echo " ------ 2.1.1 taxBarplot done ------ "
#******************************************************************

#### 2.1.2_taxKrona [genes]
mkdir -p ${taxAna_genes_path}/2.1_taxComp/2.1.2_taxKrona
# group_file 
# indir <- "1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
# outdir <- genes/2_taxAnalysis/2.1_taxComp/2.1.2_taxKrona
Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.2_taxKrona/2.1.2_krona_analysis.R \
${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.2_taxKrona/2.1.2_krona_analysis_default_genes.conf

#### 2.1.2_taxKrona [reads]
mkdir -p ${taxAna_reads_path}/2.1_taxComp/2.1.2_taxKrona
# indir <- "1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
# outdir <- reads/2_taxAnalysis/2.1_taxComp/2.1.2_taxKrona
Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.2_taxKrona/2.1.2_krona_analysis.R \
${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.2_taxKrona/2.1.2_krona_analysis_default_reads.conf

echo " ------ 2.1.2 taxKrona done ------ "
#******************************************************************

#### 2.1.3_taxCircos [genes]
mkdir -p ${taxAna_genes_path}/2.1_taxComp/2.1.3_taxCircos
# group_file 
# indir <- "1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
# outdir <- genes/2_taxAnalysis/2.1_taxComp/2.1.3_taxCircos
Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.3_taxCircos/2.1.3_taxCircos.R \
${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.3_taxCircos/2.1.3_taxCircos_default_genes.conf

#### 2.1.3_taxCircos [reads]
mkdir -p ${taxAna_reads_path}/2.1_taxComp/2.1.3_taxCircos
# indir <- "1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
# outdir <- reads/2_taxAnalysis/2.1_taxComp/2.1.3_taxCircos
Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.3_taxCircos/2.1.3_taxCircos.R \
${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.3_taxCircos/2.1.3_taxCircos_default_reads.conf

echo " ------ 2.1.3 taxCircos done ------ "
#******************************************************************
# 分组数
groups=$(cat $group_file |awk -F '\t' 'NR>1{x[$3]++;} END{for(i in x) print(i "\t" x[i])}' | wc -l )
# 总样本数
all_sample=$(cat $group_file |awk -F '\t' 'NR>1{x[$3]++;} END{for(i in x) print(i "\t" x[i])}' | awk -F "\t" '{sum+=$2}END{print sum}')
# 每组样本数（求$2的最小值）
g_sample=$(cat $group_file |awk -F '\t' 'NR>1{x[$3]++;} END{for(i in x) print(i "\t" x[i])}' | awk 'BEGIN{min = 200} {if ($2 < min) min = $2;fi} END{print min}')

# 分组报错图片位置,需要确定图片的存放位置
err_picture=${pipline_path}/sample_group_err
messages="分组数、总样本数或分组最小样本数不满足分析要求"

#### 2.1.4_taxHeatMap
## 总样本数 ≥ 3
mkdir -p ${taxAna_genes_path}/2.1_taxComp/2.1.4_taxHeatMap
mkdir -p ${taxAna_reads_path}/2.1_taxComp/2.1.4_taxHeatMap
if [[ ${all_sample} -ge 3 ]];then
    #### 2.1.4_taxHeatMap [genes]
    # group_file 
    # indir <- "1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- genes/2_taxAnalysis/2.1_taxComp/2.1.4_taxHeatMap
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.4_taxHeatMap/2.1.4_heatmap_analysis.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.4_taxHeatMap/2.1.4_heatmap_analysis_default_genes.conf

    #### 2.1.4_taxHeatMap [reads]
    # indir <- "1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "reads/2_taxAnalysis/2.1_taxComp/2.1.4_taxHeatMap"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.4_taxHeatMap/2.1.4_heatmap_analysis.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.1_taxComp/2.1.4_taxHeatMap/2.1.4_heatmap_analysis_default_reads.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > heatmap.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @heatmap.txt ${taxAna_genes_path}/2.1_taxComp/2.1.4_taxHeatMap/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > heatmap.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @heatmap.txt ${taxAna_reads_path}/2.1_taxComp/2.1.4_taxHeatMap/messages.png)
    rm heatmap.txt
fi
echo " ------ 2.1.4 taxHeatMap done ------ "
echo " ------ 2_taxAnalysis done --------- "
#-------------------------------------------------------------------------------------------------------------------#

### 2.2_alphaDiv
#### 2.2.1_alphaIndex
#分组数 ≥ 2，各分组样本数 ≥ 3    容错已添加到 2.2.1_index_plot.R 中
mkdir -p ${taxAna_genes_path}/2.2_alphaDiv/2.2.1_alphaIndex
mkdir -p ${taxAna_reads_path}/2.2_alphaDiv/2.2.1_alphaIndex
# if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 3 ]];then
    #### 2.2.1_alphaIndex [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.2_alphaDiv/2.2.1_alphaIndex"
Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.1_alphaIndex/2.2.1_index_plot.R \
${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.1_alphaIndex/2.2.1_index_plot_default_genes.conf

    #### 2.2.1_alphaIndex [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.2_alphaDiv/2.2.1_alphaIndex"
Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.1_alphaIndex/2.2.1_index_plot.R \
${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.1_alphaIndex/2.2.1_index_plot_default_reads.conf

echo " ------ 2.2.1 alphaIndex done ------ "
#******************************************************************
#source $miniconda_r/deactivate
#source $miniconda_r/activate  $qiime2_23_2 脚本里调用qiime2

#### 2.2.2_rarefaction [genes]
mkdir -p ${taxAna_genes_path}/2.2_alphaDiv/2.2.2_rarefaction
# group_file 
# indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
# outdir <- "raws/results_origin/genes/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction"

#python ${MetaGenomeDIR}/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction/2.2.2_rarefaction.py \
${MetaGenomeDIR}/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction/2.2.2_rarefaction_plot_default_genes.conf \
${MetaGenomeDIR}/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction/2.2.2_rarefaction_plot.R \
${taxAna_genes_path}/2.2_alphaDiv/2.2.2_rarefaction/rarefaction_data.json
bash ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction/2.2.2_rarefaction_qiime2.sh \
${seqsProcess_path}/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes/ \
${taxAna_genes_path}/2.2_alphaDiv/2.2.2_rarefaction/ \
${group_file}

#### 2.2.2_rarefaction [reads]
mkdir -p ${taxAna_reads_path}/2.2_alphaDiv/2.2.2_rarefaction
# indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
# outdir <- "raws/results_origin/reads/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction"
#python ${MetaGenomeDIR}/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction/2.2.2_rarefaction.py \
${MetaGenomeDIR}/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction/2.2.2_rarefaction_plot_default_reads.conf \
${MetaGenomeDIR}/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction/2.2.2_rarefaction_plot.R \
${taxAna_reads_path}/2.2_alphaDiv/2.2.2_rarefaction/rarefaction_data.json
bash ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.2_rarefaction/2.2.2_rarefaction_qiime2.sh \
${seqsProcess_path}/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads/ \
${taxAna_reads_path}/2.2_alphaDiv/2.2.2_rarefaction/ \
${group_file}
echo " ------ 2.2.2 rarefaction done ------ "
#******************************************************************
source $miniconda_r/deactivate
source $miniconda_r/activate   $r36_env
#### 2.2.3_specaccum
# 总样本数 ≥ 5；建议样本数 ≥ 10
mkdir -p ${taxAna_genes_path}/2.2_alphaDiv/2.2.3_specaccum
mkdir -p ${taxAna_reads_path}/2.2_alphaDiv/2.2.3_specaccum
if [[ ${all_sample} -ge 5 ]];then
    #### 2.2.3_specaccum [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.2_alphaDiv/2.2.3_specaccum"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.3_specaccum/2.2.3_specaccum.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.3_specaccum/2.2.3_specaccum_analysis_default_genes.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.3_specaccum/2.2.3_specaccum_analysis.R \
    ${taxAna_genes_path}/2.2_alphaDiv/2.2.3_specaccum/specaccum_data.json

    #### 2.2.3_specaccum [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.2_alphaDiv/2.2.3_specaccum"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.3_specaccum/2.2.3_specaccum.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.3_specaccum/2.2.3_specaccum_analysis_default_reads.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.3_specaccum/2.2.3_specaccum_analysis.R \
    ${taxAna_reads_path}/2.2_alphaDiv/2.2.3_specaccum/specaccum_data.json
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > specaccum.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @specaccum.txt ${taxAna_genes_path}/2.2_alphaDiv/2.2.3_specaccum/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > specaccum.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @specaccum.txt ${taxAna_reads_path}/2.2_alphaDiv/2.2.3_specaccum/messages.png)
    rm specaccum.txt
fi

echo " ------ 2.2.3 specaccum done ------ "
#******************************************************************

#### 2.2.4_rabund [genes]
mkdir -p ${taxAna_genes_path}/2.2_alphaDiv/2.2.4_rabund
# group_file 
# indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
# outdir <- "raws/results_origin/genes/2_taxAnalysis/2.2_alphaDiv/2.2.4_rabund"
python ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.4_rabund/2.2.4_rabund.py \
${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.4_rabund/2.2.4_rabund_analysis_default_genes.conf \
${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.4_rabund/2.2.4_rabund_analysis.R \
${taxAna_genes_path}/2.2_alphaDiv/2.2.4_rabund/rabund_data.json

#### 2.2.4_rabund [reads]
mkdir -p ${taxAna_reads_path}/2.2_alphaDiv/2.2.4_rabund
# indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
# outdir <- "raws/results_origin/reads/2_taxAnalysis/2.2_alphaDiv/2.2.4_rabund"
python ${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.4_rabund/2.2.4_rabund.py \
${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.4_rabund/2.2.4_rabund_analysis_default_reads.conf \
${MetaGenomeOFF}/2_taxAnalysis/2.2_alphaDiv/2.2.4_rabund/2.2.4_rabund_analysis.R \
${taxAna_reads_path}/2.2_alphaDiv/2.2.4_rabund/rabund_data.json

echo " ------ 2.2.4 rabund done ------ "
#******************************************************************
### 2.3_taxBetaDiv
#### 2.3.1_taxPCA
# 分组数 ≥ 2，总样本数 ≥ 3
mkdir -p ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.1_taxPCA
mkdir -p ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.1_taxPCA
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 3 ]];then
    #### 2.3.1_taxPCA [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.3_taxBetaDiv/2.3.1_taxPCA"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.1_taxPCA/2.3.1_taxPCA_plot.R
    ${MetaGenomeDIR}/2_taxAnalysis/2.3_taxBetaDiv/2.3.1_taxPCA/2.3.1_taxPCA_plot_default_genes.conf

    #### 2.3.1_taxPCA [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.1_taxPCA"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.1_taxPCA/2.3.1_taxPCA_plot.R
    ${MetaGenomeDIR}/2_taxAnalysis/2.3_taxBetaDiv/2.3.1_taxPCA/2.3.1_taxPCA_plot_default_reads.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > pca.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @pca.txt ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.1_taxPCA/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > pca.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @pca.txt ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.1_taxPCA/messages.png)
    rm pca.txt
fi

echo " ------ 2.3.1 taxPCA done ------ "
#******************************************************************
#### 2.3.2_taxPCoA
# 分组数 ≥ 2，总样本数 ≥ 3
mkdir -p ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.2_taxPCoA
mkdir -p ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.2_taxPCoA
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 3 ]];then
    #### 2.3.2_taxPCoA [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.3_taxBetaDiv/2.3.2_taxPCoA"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.2_taxPCoA/2.3.2_taxPCoA_plot.R \
    ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.2_taxPCoA/2.3.2_taxPCoA_plot_default_genes.conf
    #### 2.3.2_taxPCoA [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.2_taxPCoA"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.2_taxPCoA/2.3.2_taxPCoA_plot.R \
    ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.2_taxPCoA/2.3.2_taxPCoA_plot_default_reads.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > pcoa.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @pcoa.txt ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.2_taxPCoA/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > pcoa.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @pcoa.txt ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.2_taxPCoA/messages.png)
    rm pcoa.txt
fi

echo " ------ 2.3.2 taxPCoA done ------ "
#******************************************************************
#### 2.3.3_taxNMDS
# 分组数 ≥ 2，总样本数 ≥ 5；建议样本数 ≥ 10。
mkdir -p ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.3_taxNMDS
mkdir -p ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.3_taxNMDS
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 5 ]];then
    #### 2.3.3_taxNMDS [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.3_taxBetaDiv/2.3.3_taxNMDS"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.3_taxNMDS/2.3.3_taxNMDS_plot.R \
    ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.3_taxNMDS/2.3.3_taxNMDS_plot_default_genes.conf

    #### 2.3.3_taxNMDS [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.3_taxNMDS"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.3_taxNMDS/2.3.3_taxNMDS_plot.R \
    ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.3_taxNMDS/2.3.3_taxNMDS_plot_default_reads.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > nmds.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @nmds.txt ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.3_taxNMDS/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > nmds.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @nmds.txt ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.3_taxNMDS/messages.png)
    rm nmds.txt
fi

echo " ------ 2.3.3 taxNMDS done ------ "
#******************************************************************
#### 2.3.4_taxhclust -----------------------------------------------------------------------------------------------------------xxxxxxxxxxxx
# 分组数 ≥ 2，总样本数 ≥ 3
mkdir -p ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.4_taxhclust
mkdir -p ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.4_taxhclust
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 3 ]];then
    #### 2.3.4_taxhclust [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.3_taxBetaDiv/2.3.4_taxhclust"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.4_taxhclust/2.3.4_taxhclust_analysis.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.4_taxhclust/2.3.4_taxhclust_analysis_default_genes.conf

    #### 2.3.4_taxhclust [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.4_taxhclust"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.4_taxhclust/2.3.4_taxhclust_analysis.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.4_taxhclust/2.3.4_taxhclust_analysis_default_reads.conf
else
    ## hclust_tre.png/pdf/svg
    cp ${err_picture}.png ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.4_taxhclust/hclust_tre.png
    cp ${err_picture}.pdf ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.4_taxhclust/hclust_tre.pdf
    cp ${err_picture}.svg ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.4_taxhclust/hclust_tre.svg
    cp ${err_picture}.png ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.4_taxhclust/hclust_tre.png
    cp ${err_picture}.pdf ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.4_taxhclust/hclust_tre.pdf
    cp ${err_picture}.svg ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.4_taxhclust/hclust_tre.svg

    ##  hclust.tre
    touch ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.4_taxhclust/hclust.tre
    touch ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.4_taxhclust/hclust.tre
fi


echo " ------ 2.3.4 taxhclust done ------ "
#******************************************************************
#### 2.3.5_taxgroupDiff
#分组数 ≥ 2，各分组样本数 ≥ 3
mkdir -p ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.5_taxgroupDiff
mkdir -p ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.5_taxgroupDiff
if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 3 ]];then
    #### 2.3.5_taxgroupDiff [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.3_taxBetaDiv/2.3.5_taxgroupDiff"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.5_taxgroupDiff/2.3.5_taxhclust_analysis.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.5_taxgroupDiff/2.3.5_taxhclust_analysis_default_genes.conf

    #### 2.3.5_taxgroupDiff [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.3_taxBetaDiv/2.3.5_taxgroupDiff"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.5_taxgroupDiff/2.3.5_taxhclust_analysis.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.3_taxBetaDiv/2.3.5_taxgroupDiff/2.3.5_taxhclust_analysis_default_reads.conf
else
    echo -e "\tDf\tSumsOfSqs\tMeanSqs\tF.Model\tR2\tPr(>F)" > ${taxAna_genes_path}/2.3_taxBetaDiv/2.3.5_taxgroupDiff/taxGroupDiff_data.tsv
    echo -e "\tDf\tSumsOfSqs\tMeanSqs\tF.Model\tR2\tPr(>F)" > ${taxAna_reads_path}/2.3_taxBetaDiv/2.3.5_taxgroupDiff/taxGroupDiff_data.tsv
fi


echo " ------ 2.3.5 taxgroupDiff done ------ "
#******************************************************************
### 2.4_taxDiff
#### 2.4.1_taxVenn
mkdir -p ${taxAna_genes_path}/2.4_taxDiff/2.4.1_taxVenn
mkdir -p ${taxAna_reads_path}/2.4_taxDiff/2.4.1_taxVenn
if [[ ${groups} -ge 2 ]];then
    #### 2.4.1_taxVenn [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.4_taxDiff/2.4.1_taxVenn"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.1_taxVenn/2.4.1_taxVenn_analysis.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.1_taxVenn/2.4.1_taxVenn_analysis_default_genes.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.1_taxVenn/2.4.1_taxVenn_analysis.R 

    #### 2.4.1_taxVenn [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.4_taxDiff/2.4.1_taxVenn"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.1_taxVenn/2.4.1_taxVenn_analysis.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.1_taxVenn/2.4.1_taxVenn_analysis_default_reads.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.1_taxVenn/2.4.1_taxVenn_analysis.R 
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > venn.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @venn.txt ${taxAna_genes_path}/2.4_taxDiff/2.4.1_taxVenn/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > venn.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @venn.txt ${taxAna_reads_path}/2.4_taxDiff/2.4.1_taxVenn/messages.png)
    rm venn.txt
fi
echo " ------ 2.4.1 taxVenn done ------ "
#******************************************************************
#### 2.4.2_taxDiffStat
#分组数 ≥ 2，各分组样本数 ≥ 3
mkdir -p ${taxAna_genes_path}/2.4_taxDiff/2.4.2_taxDiffStat
mkdir -p ${taxAna_reads_path}/2.4_taxDiff/2.4.2_taxDiffStat
if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 3 ]];then
    #### 2.4.2_taxDiffStat [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat/2.4.2_taxDiffStat.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat/2.4.2_taxDiffStat_default_genes.conf

    #### 2.4.2_taxDiffStat [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat/2.4.2_taxDiffStat.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat/2.4.2_taxDiffStat_default_reads.conf
else
    cp ${err_picture}.png ${taxAna_genes_path}/2.4_taxDiff/2.4.2_taxDiffStat/DiffStat.png
    cp ${err_picture}.pdf ${taxAna_genes_path}/2.4_taxDiff/2.4.2_taxDiffStat/DiffStat.pdf
    cp ${err_picture}.svg ${taxAna_genes_path}/2.4_taxDiff/2.4.2_taxDiffStat/DiffStat.svg
    cp ${err_picture}.png ${taxAna_reads_path}/2.4_taxDiff/2.4.2_taxDiffStat/DiffStat.png
    cp ${err_picture}.pdf ${taxAna_reads_path}/2.4_taxDiff/2.4.2_taxDiffStat/DiffStat.pdf
    cp ${err_picture}.svg ${taxAna_reads_path}/2.4_taxDiff/2.4.2_taxDiffStat/DiffStat.svg

    echo -e "variable\tstatistic\tp.value\tmethod" > ${taxAna_genes_path}/2.4_taxDiff/2.4.2_taxDiffStat/bartlett_P.value.xls 
    echo -e "variable\tstatistic\tp.value\tmethod" > ${taxAna_genes_path}/2.4_taxDiff/2.4.2_taxDiffStat/Normality_P.value.xls
    echo -e "var\tVar1\tVar2\tvalue" > ${taxAna_genes_path}/2.4_taxDiff/2.4.2_taxDiffStat/posthoc_test-P.value.xls
    echo -e "var\tp.value\tadj.p.value" > ${taxAna_genes_path}/2.4_taxDiff/2.4.2_taxDiffStat/P.value.xls

    echo -e "variable\tstatistic\tp.value\tmethod" > ${taxAna_reads_path}/2.4_taxDiff/2.4.2_taxDiffStat/bartlett_P.value.xls 
    echo -e "variable\tstatistic\tp.value\tmethod" > ${taxAna_reads_path}/2.4_taxDiff/2.4.2_taxDiffStat/Normality_P.value.xls
    echo -e "var\tVar1\tVar2\tvalue" > ${taxAna_reads_path}/2.4_taxDiff/2.4.2_taxDiffStat/posthoc_test-P.value.xls
    echo -e "var\tp.value\tadj.p.value" > ${taxAna_reads_path}/2.4_taxDiff/2.4.2_taxDiffStat/P.value.xls
fi


echo " ------ 2.4.2 taxDiffStat done ------ "
#******************************************************************
#### 2.4.3_taxDiffHeatMap 
# 总样本数 ≥ 3
mkdir -p ${taxAna_genes_path}/2.4_taxDiff/2.4.3_taxDiffHeatMap
mkdir -p ${taxAna_reads_path}/2.4_taxDiff/2.4.3_taxDiffHeatMap
if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 3 ]];then
# if [[ ${all_sample} -ge 3 ]];then
    #### 2.4.3_taxDiffHeatMap [genes]
    # group_file 
    # indir <- "raws/results_origin/genes/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.4_taxDiff/2.4.3_taxDiffHeatMap"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.3_taxDiffHeatMap/2.4.3_taxDiffHeatMap.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.3_taxDiffHeatMap/2.4.3_taxDiffHeatMap_default_genes.conf

    #### 2.4.3_taxDiffHeatMap [reads]
    # indir <- "raws/results_origin/reads/2_taxAnalysis/2.4_taxDiff/2.4.2_taxDiffStat"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.4_taxDiff/2.4.3_taxDiffHeatMap"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.3_taxDiffHeatMap/2.4.3_taxDiffHeatMap.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.3_taxDiffHeatMap/2.4.3_taxDiffHeatMap_default_reads.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > diff_ht.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @diff_ht.txt ${taxAna_genes_path}/2.4_taxDiff/2.4.3_taxDiffHeatMap/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > diff_ht.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @diff_ht.txt ${taxAna_reads_path}/2.4_taxDiff/2.4.3_taxDiffHeatMap/messages.png)
    rm diff_ht.txt
fi


echo " ------ 2.4.3 taxDiffHeatMap done ------ "
#******************************************************************
#### 2.4.4_taxLEfSe
#分组数 ≥ 2，各分组样本数 ≥ 3
mkdir -p ${taxAna_genes_path}/2.4_taxDiff/2.4.4_taxLEfSe
mkdir -p ${taxAna_reads_path}/2.4_taxDiff/2.4.4_taxLEfSe
if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 3 ]];then
    #### 2.4.4_taxLEfSe [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.4_taxDiff/2.4.4_taxLEfSe"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.4_taxLEfSe/2.4.4_taxLEfSe.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.4_taxLEfSe/2.4.4_taxLEfSe_1_default_genes.conf

    #### 2.4.4_taxLEfSe [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.4_taxDiff/2.4.4_taxLEfSe"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.4_taxLEfSe/2.4.4_taxLEfSe.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.4_taxLEfSe/2.4.4_taxLEfSe_1_default_reads.conf
else
    cp ${err_picture}.pdf ${taxAna_genes_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_effect_size_rank.pdf
    cp ${err_picture}.png ${taxAna_genes_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_effect_size_rank.png
    cp ${err_picture}.svg ${taxAna_genes_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_effect_size_rank.svg
    cp ${err_picture}.pdf ${taxAna_reads_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_effect_size_rank.pdf
    cp ${err_picture}.png ${taxAna_reads_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_effect_size_rank.png
    cp ${err_picture}.svg ${taxAna_reads_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_effect_size_rank.svg

    cp ${err_picture}.pdf ${taxAna_genes_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_cladogram.pdf
    cp ${err_picture}.png ${taxAna_genes_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_cladogram.png
    cp ${err_picture}.svg ${taxAna_genes_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_cladogram.svg
    cp ${err_picture}.pdf ${taxAna_reads_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_cladogram.pdf
    cp ${err_picture}.png ${taxAna_reads_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_cladogram.png
    cp ${err_picture}.svg ${taxAna_reads_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_cladogram.svg

    echo -e "Taxa\tAbundace\tGroup\tLDA_score\tPvalue" > ${taxAna_genes_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_results.xls
    echo -e "Taxa\tAbundace\tGroup\tLDA_score\tPvalue" > ${taxAna_reads_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_results.xls

    touch ${taxAna_genes_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_cladogram.bin
    touch ${taxAna_reads_path}/2.4_taxDiff/2.4.4_taxLEfSe/lefse_cladogram.bin
fi


echo " ------ 2.4.4 taxLEfSe done ------ "
#******************************************************************
#### 2.4.5_taxPLSDA
# 分组数 ≥ 2，总样本数 ≥ 3
mkdir -p ${taxAna_genes_path}/2.4_taxDiff/2.4.5_taxPLSDA
mkdir -p ${taxAna_reads_path}/2.4_taxDiff/2.4.5_taxPLSDA
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 3 ]];then
    #### 2.4.5_taxPLSDA [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.4_taxDiff/2.4.5_taxPLSDA"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.5_taxPLSDA/2.4.5_taxPLSDA_plot.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.5_taxPLSDA/2.4.5_taxPLSDA_plot_default_genes.conf

    #### 2.4.5_taxPLSDA [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.4_taxDiff/2.4.5_taxPLSDA"
    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.5_taxPLSDA/2.4.5_taxPLSDA_plot.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.5_taxPLSDA/2.4.5_taxPLSDA_plot_default_reads.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > plsda.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @plsda.txt ${taxAna_genes_path}/2.4_taxDiff/2.4.5_taxPLSDA/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > plsda.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @plsda.txt ${taxAna_reads_path}/2.4_taxDiff/2.4.5_taxPLSDA/messages.png)
    rm plsda.txt
fi
echo " ------ 2.4.5 taxPLSDA done ------ "
#******************************************************************
#### 2.4.6_taxRF
# 分组数 ≥ 2，其中至少有一个分组的样本数 ≥ 4。
mkdir -p ${taxAna_genes_path}/2.4_taxDiff/2.4.6_taxRF
mkdir -p ${taxAna_reads_path}/2.4_taxDiff/2.4.6_taxRF
if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 4 ]];then
    #### 2.4.6_taxRF [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF/2.4.6_taxRF.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF/2.4.6_taxRF_default_genes.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF/2.4.6_taxRF_plot.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF/2.4.6_taxRF_plot_default_genes.conf

    #### 2.4.6_taxRF [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF/2.4.6_taxRF.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF/2.4.6_taxRF_default_reads.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF/2.4.6_taxRF_plot.R \
    ${MetaGenomeOFF}/2_taxAnalysis/2.4_taxDiff/2.4.6_taxRF/2.4.6_taxRF_plot_default_reads.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > txrf.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @txrf.txt ${taxAna_genes_path}/2.4_taxDiff/2.4.6_taxRF/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > txrf.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @txrf.txt ${taxAna_reads_path}/2.4_taxDiff/2.4.6_taxRF/messages.png)
    rm txrf.txt
fi

echo " ------ 2.4.6 taxRF done ------ "
#******************************************************************
### 2.5_network
# 总样本数 ≥ 10
#### 2.5.1_createNet [genes]
mkdir -p ${taxAna_genes_path}/2.5_network/2.5.1_createNet
mkdir -p ${taxAna_reads_path}/2.5_network/2.5.1_createNet
if [[ ${all_sample} -ge 10 ]];then
    #### 2.5.1_createNet [genes]
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.5_network/2.5.1_createNet"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.1_createNet/2.5.1_createNet.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.1_createNet/2.5.1_createNet_default_genes.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.1_createNet/2.5.1_createNet.R 

    #### 2.5.1_createNet [reads]
    # indir <- "raws/results_origin/1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.5_network/2.5.1_createNet"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.1_createNet/2.5.1_createNet.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.1_createNet/2.5.1_createNet_default_reads.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.1_createNet/2.5.1_createNet.R 
else
    echo ${messages} > ${taxAna_genes_path}/2.5_network/2.5.1_createNet/data.json
    echo ${messages} > ${taxAna_reads_path}/2.5_network/2.5.1_createNet/data.json
    touch ${taxAna_genes_path}/2.5_network/2.5.1_createNet/data.bin
    touch ${taxAna_reads_path}/2.5_network/2.5.1_createNet/data.bin
fi


echo " ------ 2.5.1 createNet done ------ "
#******************************************************************
#### 2.5.2_visualizeNet
# 总样本数 ≥ 10 -- 依赖于 2.5.1的输出
mkdir -p ${taxAna_genes_path}/2.5_network/2.5.2_visualizeNet
mkdir -p ${taxAna_reads_path}/2.5_network/2.5.2_visualizeNet
if [[ ${all_sample} -ge 10 ]];then
    #### 2.5.2_visualizeNet [genes]
    # indir <- raws/results_origin/genes/2_taxAnalysis/2.5_network/2.5.1_createNet
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.5_network/2.5.2_visualizeNet"

    # 2023.1.10 获取2.5.1_createNet/data.json 中 nodeCount 的值 ，将值替换给 2.5.2的.conf文件

    topn=$(awk -F ":" '/nodeCount/{print $NF}' ${taxAna_genes_path}/2.5_network/2.5.1_createNet/data.json | sed 's/ //g')
    awk -F " " -v topn=${topn} '{if($0 ~/topn/){gsub($NF,topn)}print $0}' \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.2_visualizeNet/2.5.2_visualizeNet_default_genes.conf > \
    2.5.2_visualizeNet_default_genes_tmp.conf

    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.2_visualizeNet/2.5.2_visualizeNet.R \
    2.5.2_visualizeNet_default_genes_tmp.conf

    #### 2.5.2_visualizeNet [reads]
    # indir <- raws/results_origin/reads/2_taxAnalysis/2.5_network/2.5.1_createNet
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.5_network/2.5.2_visualizeNet"

    topn=$(awk -F ":" '/nodeCount/{print $NF}' ${taxAna_reads_path}/2.5_network/2.5.1_createNet/data.json | sed 's/ //g')
    awk -F " " -v topn=${topn} '{if($0 ~/topn/){gsub($NF,topn)}print $0}' \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.2_visualizeNet/2.5.2_visualizeNet_default_reads.conf > \
    2.5.2_visualizeNet_default_reads_tmp.conf 

    Rscript ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.2_visualizeNet/2.5.2_visualizeNet.R \
    2.5.2_visualizeNet_default_reads_tmp.conf

    rm 2.5.2_visualizeNet_default_genes_tmp.conf 2.5.2_visualizeNet_default_reads_tmp.conf

else
    cp ${err_picture}.pdf ${taxAna_genes_path}/2.5_network/2.5.2_visualizeNet/network.pdf
    cp ${err_picture}.png ${taxAna_genes_path}/2.5_network/2.5.2_visualizeNet/network.png
    cp ${err_picture}.svg ${taxAna_genes_path}/2.5_network/2.5.2_visualizeNet/network.svg

    cp ${err_picture}.pdf ${taxAna_reads_path}/2.5_network/2.5.2_visualizeNet/network.pdf
    cp ${err_picture}.png ${taxAna_reads_path}/2.5_network/2.5.2_visualizeNet/network.png
    cp ${err_picture}.svg ${taxAna_reads_path}/2.5_network/2.5.2_visualizeNet/network.svg

    touch ${taxAna_genes_path}/2.5_network/2.5.2_visualizeNet/network.gml
    touch ${taxAna_reads_path}/2.5_network/2.5.2_visualizeNet/network.gml
fi
echo " ------ 2.5.2 visualizeNet done ------ "
#******************************************************************

#### 2.5.3_topoIndex
# 总样本数 ≥ 10 -- 依赖于 2.5.1的输出
mkdir -p ${taxAna_genes_path}/2.5_network/2.5.3_topoIndex
mkdir -p ${taxAna_reads_path}/2.5_network/2.5.3_topoIndex
if [[ ${all_sample} -ge 10 ]];then
    #### 2.5.3_topoIndex [genes]
    # indir <- raws/results_origin/genes/2_taxAnalysis/2.5_network/2.5.1_createNet
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.5_network/2.5.3_topoIndex"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.3_topoIndex/2.5.3_topoIndex.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.3_topoIndex/2.5.3_topoIndex_default_genes.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.3_topoIndex/2.5.3_topoIndex.R 

    #### 2.5.3_topoIndex [reads]
    # indir <- raws/results_origin/reads/2_taxAnalysis/2.5_network/2.5.1_createNet
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.5_network/2.5.3_topoIndex"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.3_topoIndex/2.5.3_topoIndex.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.3_topoIndex/2.5.3_topoIndex_default_reads.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.3_topoIndex/2.5.3_topoIndex.R 
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > topoindex.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @topoindex.txt ${taxAna_genes_path}/2.5_network/2.5.3_topoIndex/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > topoindex.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @topoindex.txt ${taxAna_reads_path}/2.5_network/2.5.3_topoIndex/messages.png)
    rm topoindex.txt
fi
echo " ------ 2.5.3 topoIndex done ------ "
#******************************************************************

#### 2.5.4_degreeDistr
mkdir -p ${taxAna_genes_path}/2.5_network/2.5.4_degreeDistr
mkdir -p ${taxAna_reads_path}/2.5_network/2.5.4_degreeDistr
if [[ ${all_sample} -ge 10 ]];then
    #### 2.5.4_degreeDistr [genes]
    # indir <- raws/results_origin/genes/2_taxAnalysis/2.5_network/2.5.1_createNet
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.5_network/2.5.4_degreeDistr"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.4_degreeDistr/2.5.4_degreeDistr.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.4_degreeDistr/2.5.4_degreeDistr_default_genes.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.4_degreeDistr/2.5.4_degreeDistr.R 

    #### 2.5.4_degreeDistr [reads]
    # indir <- raws/results_origin/reads/2_taxAnalysis/2.5_network/2.5.1_createNet
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.5_network/2.5.4_degreeDistr"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.4_degreeDistr/2.5.4_degreeDistr.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.4_degreeDistr/2.5.4_degreeDistr_default_reads.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.4_degreeDistr/2.5.4_degreeDistr.R 
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > degree.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @degree.txt ${taxAna_genes_path}/2.5_network/2.5.4_degreeDistr/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > degree.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @degree.txt ${taxAna_reads_path}/2.5_network/2.5.4_degreeDistr/messages.png)
    rm degree.txt
fi
echo " ------ 2.5.4 degreeDistr done ------ "
#******************************************************************

#### 2.5.5_zipiPage
mkdir -p ${taxAna_genes_path}/2.5_network/2.5.5_zipiPage
mkdir -p ${taxAna_reads_path}/2.5_network/2.5.5_zipiPage
if [[ ${all_sample} -ge 10 ]];then
    #### 2.5.5_zipiPage [genes]
    # indir <- raws/results_origin/genes/2_taxAnalysis/2.5_network/2.5.1_createNet
    # outdir <- "raws/results_origin/genes/2_taxAnalysis/2.5_network/2.5.5_zipiPage"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.5_zipiPage/2.5.5_zipiPage.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.5_zipiPage/2.5.5_zipiPage_default_genes.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.5_zipiPage/2.5.5_zipiPage.R

    #### 2.5.5_zipiPage [reads]
    # indir <- raws/results_origin/reads/2_taxAnalysis/2.5_network/2.5.1_createNet
    # outdir <- "raws/results_origin/reads/2_taxAnalysis/2.5_network/2.5.5_zipiPage"
    python ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.5_zipiPage/2.5.5_zipiPage.py \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.5_zipiPage/2.5.5_zipiPage_default_reads.conf \
    ${MetaGenomeOFF}/2_taxAnalysis/2.5_network/2.5.5_zipiPage/2.5.5_zipiPage.R
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > zipi.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @zipi.txt ${taxAna_genes_path}/2.5_network/2.5.5_zipiPage/messages.png)
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > zipi.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @zipi.txt ${taxAna_reads_path}/2.5_network/2.5.5_zipiPage/messages.png)
    rm zipi.txt
fi
echo " ------ 2.5.5 zipiPage done ------ "
#******************************************************************

#-------------------------------------------------------------------------------------------------------------------#
## 3_funcAnalysis
funAna_path=genes/3_funcAnalysis
### 3.1_funcComp
#### 3.1.1_funcCompStat
mkdir -p ${funAna_path}/3.1_funcComp/3.1.1_funcCompStat
# group_file 
# indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
# outdir <- "raws/results_origin/genes/3_funcAnalysis/3.1_funcComp/3.1.1_funcCompStat"
Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.1_funcComp/3.1.1_funcCompStat/3.1.1_func_composition_stat.R \
${MetaGenomeOFF}/3_funcAnalysis/3.1_funcComp/3.1.1_funcCompStat/3.1.1_func_composition_stat_default.conf

echo " ------ 3.1.1 funcCompStat done ------ "

#### 3.1.2_funcCircos
mkdir -p ${funAna_path}/3.1_funcComp/3.1.2_funcCircos
# group_file 
# indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
# outdir <- "raws/results_origin/genes/3_funcAnalysis/3.1_funcComp/3.1.2_funcCircos"
Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.1_funcComp/3.1.2_funcCircos/3.1.2_funcCircos.R \
${MetaGenomeOFF}/3_funcAnalysis/3.1_funcComp/3.1.2_funcCircos/3.1.2_funcCircos_default.conf

echo " ------ 3.1.2 funcCircos done ------ "
#### 3.1.3_funcHeatMap
# 分组数 ≥ 2，总样本数 ≥ 2。
mkdir -p ${funAna_path}/3.1_funcComp/3.1.3_funcHeatMap
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 2 ]];then
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.1_funcComp/3.1.3_funcHeatMap"
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.1_funcComp/3.1.3_funcHeatMap/3.1.3_func_heatmap_analysis.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.1_funcComp/3.1.3_funcHeatMap/3.1.3_func_heatmap_analysis_default.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > fheatmap.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @fheatmap.txt ${funAna_path}/3.1_funcComp/3.1.3_funcHeatMap/messages.png)
    rm fheatmap.txt
fi

echo " ------ 3.1.3 funcHeatMap done ------ "
### 3.2_funcBetaDiff
#### 3.2.1_funcPCA
# 分组数 ≥ 2，总样本数 ≥ 3
mkdir -p ${funAna_path}/3.2_funcBetaDiff/3.2.1_funcPCA
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 3 ]];then
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA"
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA/3.2.1_funcPCA_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA/3.2.1_funcPCA_plot_CAZy_subF_TPM.conf
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA/3.2.1_funcPCA_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA/3.2.1_funcPCA_plot_eggNOG_OG_TPM.conf
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA/3.2.1_funcPCA_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA/3.2.1_funcPCA_plot_KEGG_KO_TPM.conf
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA/3.2.1_funcPCA_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.1_funcPCA/3.2.1_funcPCA_plot_MetaCyc_EC_TPM.conf

    
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > fpca.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @fpca.txt ${funAna_path}/3.2_funcBetaDiff/3.2.1_funcPCA/messages.png)
    rm fpca.txt
fi

echo " ------ 3.2.1 funcPCA done ------ "
#### 3.2.2_funcPCoA
# 分组数 ≥ 2，总样本数 ≥ 3
mkdir -p ${funAna_path}/3.2_funcBetaDiff/3.2.2_funcPCoA
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 3 ]];then
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # -- outdir <- "raws/results_origin/genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA"
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA/3.2.2_funcPCoA_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA/3.2.2_funcPCoA_plot_CAZy_subF_RC.conf
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA/3.2.2_funcPCoA_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA/3.2.2_funcPCoA_plot_eggNOG_OG_RC.conf
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA/3.2.2_funcPCoA_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA/3.2.2_funcPCoA_plot_KEGG_KO_RC.conf
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA/3.2.2_funcPCoA_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.2_funcPCoA/3.2.2_funcPCoA_plot_MetaCyc_EC_RC.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > fpcoa.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @fpcoa.txt ${funAna_path}/3.2_funcBetaDiff/3.2.2_funcPCoA/messages.png)
    rm fpcoa.txt
fi

echo " ------ 3.2.2 funcPCoA done ------ "
#### 3.2.3_funcNMDS
# 分组数 ≥ 2，总样本数 ≥ 5；建议样本数 ≥ 10。
mkdir -p ${funAna_path}/3.2_funcBetaDiff/3.2.3_funcNMDS
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 5 ]];then
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS"
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS/3.2.3_funcNMDS_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS/3.2.3_funcNMDS_plot_CAZy_subF_RC.conf
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS/3.2.3_funcNMDS_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS/3.2.3_funcNMDS_plot_eggNOG_OG_RC.conf
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS/3.2.3_funcNMDS_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS/3.2.3_funcNMDS_plot_KEGG_KO_RC.conf
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS/3.2.3_funcNMDS_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.3_funcNMDS/3.2.3_funcNMDS_plot_MetaCyc_EC_RC.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > fnmds.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @fnmds.txt ${funAna_path}/3.2_funcBetaDiff/3.2.3_funcNMDS/messages.png)
    rm fnmds.txt
fi

echo " ------ 3.2.3 funcNMDS done ------ "
#### 3.2.4_funcHclust
# 分组数 ≥ 2，总样本数 ≥ 3
mkdir -p ${funAna_path}/3.2_funcBetaDiff/3.2.4_funcHclust
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 3 ]];then
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.4_funcHclust"
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.4_funcHclust/3.2.4_funcHclust_analysis.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.4_funcHclust/3.2.4_funcHclust_analysis_default.conf
else
    cp ${err_picture}.png ${funAna_path}/3.2_funcBetaDiff/3.2.4_funcHclust/hclust_tre.png
    cp ${err_picture}.pdf ${funAna_path}/3.2_funcBetaDiff/3.2.4_funcHclust/hclust_tre.pdf
    cp ${err_picture}.svg ${funAna_path}/3.2_funcBetaDiff/3.2.4_funcHclust/hclust_tre.svg
    ##  hclust.tre
    touch ${funAna_path}/3.2_funcBetaDiff/3.2.4_funcHclust/hclust.tre
fi

echo " ------ 3.2.4 funcHclust done ------ "

#### 3.2.5_funcGroupDiff
#分组数 ≥ 2，各分组样本数 ≥ 3
mkdir -p ${funAna_path}/3.2_funcBetaDiff/3.2.5_funcGroupDiff
if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 3 ]];then
    # group_file 
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.2_funcBetaDiff/3.2.5_funcGroupDiff"
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.5_funcGroupDiff/3.2.5_funcGroupDiff_analysis.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.2_funcBetaDiff/3.2.5_funcGroupDiff/3.2.5_funcGroupDiff_analysis_default.conf
else
    echo -e "\tDf\tSumsOfSqs\tMeanSqs\tF.Model\tR2\tPr(>F)" > ${funAna_path}/3.2_funcBetaDiff/3.2.5_funcGroupDiff/funcGroupDiff_data.tsv
fi
echo " ------ 3.2.5 funcGroupDiff done ------ "
### 3.3_funcDiff
#### 3.3.1_funcVenn
# 分组数 ≥ 2
mkdir -p ${funAna_path}/3.3_funcDiff/3.3.1_funcVenn
if [[ ${groups} -ge 2 ]];then
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.3_funcDiff/3.3.1_funcVenn"
    python ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.1_funcVenn/3.3.1_funcVenn.py \
    ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.1_funcVenn/3.3.1_funcVenn_default.conf \
    ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.1_funcVenn/3.3.1_funcVenn.R 
else
    echo ${messages} > ${funAna_path}/3.3_funcDiff/3.3.1_funcVenn/data.json
    touch ${funAna_path}/3.3_funcDiff/3.3.1_funcVenndata.tsv
fi
echo " ------ 3.3.1 funcVenn done ------ "
#### 3.3.2_funcDiffStat
#分组数 ≥ 2，各分组样本数 ≥ 3
mkdir -p ${funAna_path}/3.3_funcDiff/3.3.2_funcDiffStat
if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 3 ]];then
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.3_funcDiff/3.3.2_funcDiffStat"
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.2_funcDiffStat/3.3.2_funcDiffStat.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.2_funcDiffStat/3.3.2_funcDiffStat_default.conf
else
    cp ${err_picture}.png ${funAna_path}/3.3_funcDiff/3.3.2_funcDiffStat/DiffStat.png
    cp ${err_picture}.pdf ${funAna_path}/3.3_funcDiff/3.3.2_funcDiffStat/DiffStat.pdf
    cp ${err_picture}.svg ${funAna_path}/3.3_funcDiff/3.3.2_funcDiffStat/DiffStat.svg

    echo -e "variable\tstatistic\tp.value\tmethod" > ${funAna_path}/3.3_funcDiff/3.3.2_funcDiffStat/bartlett_P.value.xls 
    echo -e "variable\tstatistic\tp.value\tmethod" > ${funAna_path}/3.3_funcDiff/3.3.2_funcDiffStat/Normality_P.value.xls
    echo -e "var\tVar1\tVar2\tvalue" > ${funAna_path}/3.3_funcDiff/3.3.2_funcDiffStat/posthoc_test-P.value.xls
    echo -e "var\tp.value\tadj.p.value" > ${funAna_path}/3.3_funcDiff/3.3.2_funcDiffStat/P.value.xls
fi

echo " ------ 3.3.2 funcDiffStat done ------ "
#### 3.3.3_funcDiffHeatMap
## 总样本数 ≥ 3
mkdir -p ${funAna_path}/3.3_funcDiff/3.3.3_funcDiffHeatMap
if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 3 ]];then
    # indir <- "raws/results_origin/genes/3_funcAnalysis/3.3_funcDiff/3.3.2_funcDiffStat"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.3_funcDiff/3.3.3_funcDiffHeatMap"
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.3_funcDiffHeatMap/3.3.3_funcDiffHeatMap.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.3_funcDiffHeatMap/3.3.3_funcDiffHeatMap_default.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > fheat.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @fheat.txt ${funAna_path}/3.3_funcDiff/3.3.3_funcDiffHeatMap/messages.png)
    rm fheat.txt
fi

echo " ------ 3.3.3 funcDiffHeatMap done ------ "
#### 3.3.4_funcLEfSe
#分组数 ≥ 2，各分组样本数 ≥ 3
mkdir -p ${funAna_path}/3.3_funcDiff/3.3.4_funcLEfSe
if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 3 ]];then
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.3_funcDiff/3.3.4_funcLEfSe"
    python ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.4_funcLEfSe/3.3.4_funcLEfSe.py \
    ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.4_funcLEfSe/3.3.4_funcLEfSe_1_default.conf
else
    cp ${err_picture}.png ${funAna_path}/3.3_funcDiff/3.3.4_funcLEfSe/lefse_effect_size_rank.png
    cp ${err_picture}.pdf ${funAna_path}/3.3_funcDiff/3.3.4_funcLEfSe/lefse_effect_size_rank.pdf
    cp ${err_picture}.svg ${funAna_path}/3.3_funcDiff/3.3.4_funcLEfSe/lefse_effect_size_rank.svg
    cp ${err_picture}.png ${funAna_path}/3.3_funcDiff/3.3.4_funcLEfSe/lefse_cladogram.png
    cp ${err_picture}.pdf ${funAna_path}/3.3_funcDiff/3.3.4_funcLEfSe/lefse_cladogram.pdf
    cp ${err_picture}.svg ${funAna_path}/3.3_funcDiff/3.3.4_funcLEfSe/lefse_cladogram.svg
  
    echo -e "Taxa\tAbundace\tGroup\tLDA_score\tPvalue" > ${funAna_path}/3.3_funcDiff/3.3.4_funcLEfSe/lefse_results.xls
    touch ${funAna_path}/3.3_funcDiff/3.3.4_funcLEfSe/lefse_cladogram.bin
fi


echo " ------ 3.3.4 funcLEfSe done ------ "
#### 3.3.5_funcPLSDA
# 分组数 ≥ 2，总样本数 ≥ 3
mkdir -p ${funAna_path}/3.3_funcDiff/3.3.5_funcPLSDA
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 3 ]];then
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.3_funcDiff/3.3.5_funcPLSDA"
    Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.5_funcPLSDA/3.3.5_funcPLSDA.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.5_funcPLSDA/3.3.5_funcPLSDA_default.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > flefse.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @flefse.txt ${funAna_path}/3.3_funcDiff/3.3.5_funcPLSDA/messages.png)
    rm flefse.txt
fi

echo " ------ 3.3.5 funcPLSDA done ------ "
#### 3.3.6_funcRF
# 分组数 ≥ 2，其中至少有一个分组的样本数 ≥ 4。
mkdir -p ${funAna_path}/3.3_funcDiff/3.3.6_funcRF
if [[ ${groups} -ge 2 ]] && [[ ${g_sample} -ge 4 ]];then
    # indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # outdir <- "raws/results_origin/genes/3_funcAnalysis/3.3_funcDiff/3.3.6_funcRF"
    python ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.6_funcRF/3.3.6_funcRF.py \
    ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.6_funcRF/3.3.6_funcRF_default.conf \
    ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.6_funcRF/3.3.6_funcRF_plot.R \
    ${MetaGenomeOFF}/3_funcAnalysis/3.3_funcDiff/3.3.6_funcRF/3.3.6_funcRF_plot_default.conf 
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > frf.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @frf.txt ${funAna_path}/3.3_funcDiff/3.3.6_funcRF/messages.png)
    rm frf.txt
fi

echo " ------ 3.3.6 funcRF done ------ "

### 3.4_psnlAnalysis
#### 3.4.1_keggMap
mkdir -p ${funAna_path}/3.4_psnlAnalysis/3.4.1_keggMap
# indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
# outdir <- "raws/results_origin/genes/3_funcAnalysis/3.4_psnlAnalysis/3.4.1_keggMap"
# kegg_path <- "database/metagenome/kegg_pathway" 
# change conf
indir=$(awk -F "\"" '/^indir/{print $2}'  ${MetaGenomeOFF}/3_funcAnalysis/3.4_psnlAnalysis/3.4.1_keggMap/3.4.1_keggMap_analysis_default.conf)
pathway=$(awk 'NR<11&&NR!=1{print $1}' ${indir}/KEGG_L3_RC.tsv|tr "\n" " "|sed 's/ /","/g'|sed 's/","$//')
cp ${MetaGenomeOFF}/3_funcAnalysis/3.4_psnlAnalysis/3.4.1_keggMap/3.4.1_keggMap_analysis_default.conf ./3.4.1_keggMap_analysis_defualt.conf
echo -e "koID <- c(\"${pathway}\")" >> ./3.4.1_keggMap_analysis_defualt.conf
echo -e "kegg_path <- \"${MetaGenomeDIR}/database/metagenome/kegg_pathway\"" >> ./3.4.1_keggMap_analysis_defualt.conf
# use new conf
Rscript ${MetaGenomeOFF}/3_funcAnalysis/3.4_psnlAnalysis/3.4.1_keggMap/3.4.1_keggMap_analysis.R \
./3.4.1_keggMap_analysis_defualt.conf
# ${MetaGenomeOFF}/3_funcAnalysis/3.4_psnlAnalysis/3.4.1_keggMap/3.4.1_keggMap_analysis_default.conf 
# ${MetaGenomeOFF}/database/metagenome/kegg_pathway
[[ ! "x$(ls ${funAna_path}/3.4_psnlAnalysis/3.4.1_keggMap)" == "x" ]] && rm -f ./3.4.1_keggMap_analysis_defualt.conf || echo "----3.4.1 failed"

echo " ------ 3.4.1 keggMap done ------ "
## 4_taxFuncCorr
taxFun_path=genes/4_taxFuncCorr
### 4.1_corrAnalysis
#### 4.1.1_procrustes
# 分组数 ≥ 2，总样本数 ≥ 3
mkdir -p ${taxFun_path}/4.1_corrAnalysis/4.1.1_procrustes
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 3 ]];then
    # funcdir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # taxadir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/4_taxFuncCorr/4.1_corrAnalysis/4.1.1_procrustes"
    # kegg_path <- "database/metagenome/kegg_pathway" 
    Rscript ${MetaGenomeOFF}/4_taxFuncCorr/4.1_corrAnalysis/4.1.1_procrustes/4.1.1_procrustes_plot.R \
    ${MetaGenomeOFF}/4_taxFuncCorr/4.1_corrAnalysis/4.1.1_procrustes/4.1.1_procrustes_plot_default.conf
else
    (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > procrustes.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @procrustes.txt ${taxFun_path}/4.1_corrAnalysis/4.1.1_procrustes/messages.png)
    rm procrustes.txt
fi

echo " ------ 4.1.1 procrustes done ------ "
#### 4.1.2_linearRegression
# 分组数 ≥ 2，总样本数 ≥ 3
mkdir -p ${taxFun_path}/4.1_corrAnalysis/4.1.2_linearRegression
if [[ ${groups} -ge 2 ]] && [[ ${all_sample} -ge 3 ]];then
    # funcdir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
    # taxadir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes"
    # outdir <- "raws/results_origin/genes/4_taxFuncCorr/4.1_corrAnalysis/4.1.2_linearRegression"
    Rscript ${MetaGenomeOFF}/4_taxFuncCorr/4.1_corrAnalysis/4.1.2_linearRegression/4.1.2_linearRegression_plot.R \
    ${MetaGenomeOFF}/4_taxFuncCorr/4.1_corrAnalysis/4.1.2_linearRegression/4.1.2_linearRegression_plot_default.conf
else
     (echo ${messages} | sed 's/^/text 70,80 "/;s/$/"/' > linear.txt )&&(magick -size 800x150 xc:white -pointsize 30 -font ${MetaGenomeOFF}/NotoSerifCJKsc-Regular.otf -fill black -draw @linear.txt ${taxFun_path}/4.1_corrAnalysis/4.1.2_linearRegression/messages.png)
    rm linear.txt
fi

echo " ------ 4.1.2 linearRegression done ------ "

### 4.2_contriAnalysis
mkdir -p ${taxFun_path}/4.2_contriAnalysis/4.2.1_taxContribution
# indir <- "raws/results_origin/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes"
# fst <- "pubs/geneMetaTable.fst"
# KO2PWY_path <- "pipline/database/KEGG_pathways_to_KO.tsv"
# outdir <- "raws/results_origin/genes/4_taxFuncCorr/4.2_contriAnalysis/4.2.1_taxContribution"
# change conf
indir=$(awk -F "\"" '/^indir/{print $2}'  ${MetaGenomeOFF}/4_taxFuncCorr/4.2_contriAnalysis/4.2.1_taxContribution/4.2.1_taxContribution_analysis_default.conf)
db=$(awk -F "\"" '/^database/||/^level2/||/^abundance/{print $2}' ${MetaGenomeOFF}/4_taxFuncCorr/4.2_contriAnalysis/4.2.1_taxContribution/4.2.1_taxContribution_analysis_default.conf | tr "\n" "_" | sed 's/_$//')
pathway=$(awk 'NR==2{print $1}' ${indir}/${db}.tsv)
cp ${MetaGenomeOFF}/4_taxFuncCorr/4.2_contriAnalysis/4.2.1_taxContribution/4.2.1_taxContribution_analysis_default.conf ./4.2.1_taxContribution_analysis_default.conf
echo -e "pathway <- \"${pathway}\"" >> ./4.2.1_taxContribution_analysis_default.conf
echo -e "KO2PWY_path <- \"${MetaGenomeDIR}/database/metagenome/KEGG_ko2KO/KEGG_pathways_to_KO.tsv\"" >> ./4.2.1_taxContribution_analysis_default.conf
# use new conf
Rscript ${MetaGenomeOFF}/4_taxFuncCorr/4.2_contriAnalysis/4.2.1_taxContribution/4.2.1_taxContribution_analysis.R \
./4.2.1_taxContribution_analysis_default.conf
# ${MetaGenomeOFF}/4_taxFuncCorr/4.2_contriAnalysis/4.2.1_taxContribution/4.2.1_taxContribution_analysis_default.conf
[[ ! "x$(ls ${taxFun_path}/4.2_contriAnalysis/4.2.1_taxContribution)" == "x" ]] && rm -f ./4.2.1_taxContribution_analysis_default.conf || echo "----4.2.1 failed"

echo " ------ 4.2.1 linearRegression done ------ "

echo "-*-*-*-*-*-*- flow finished -*-*-*-*-*-*-"