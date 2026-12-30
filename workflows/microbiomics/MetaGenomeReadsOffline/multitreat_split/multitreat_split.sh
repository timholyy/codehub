#!/usr/bin/env bash

## shanghai vs nanjing
place=$(echo `pwd` |cut -f2 -d"/")
if [ $place == "PERSONALBIO" ];then
    if [ `whoami | grep -c "^[a-z]"` -gt 0 ];then 
        echo "南京HPC" ;
        MetaGenomeDIR=/PERSONALBIO/work/microbio/m00/software/pipline/MetaGenomeOffline  ## git 远程仓库位置
        pipline_path=${MetaGenomeDIR}/multitreat_split
        database_path=/PERSONALBIO/work/microbio/m00/project/MetaGenome/database/metagenome/geneset
        ## 绘图环境
        miniconda_r=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/bin
        r36_env=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/envs/R3.6.1
        miniconda_picrust=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/bin
        picrust2_env=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/envs/picrust2
    else
        echo "上海HPC" ;
        MetaGenomeDIR=/PERSONALBIO/Work/Rd/Rd01/MetaGenome  ## git 远程仓库位置
        pipline_path=${MetaGenomeDIR}/createDataSet
        database_path=${MetaGenomeDIR}/database/metagenome/geneset
        ## 绘图环境
        miniconda_r=/PERSONALBIO/Publicsoftware/miniconda2/bin
        r36_env=/PERSONALBIO/Work/Mb/Mb07/.conda/envs/R3.6
        miniconda_picrust=/PERSONALBIO/Publicsoftware/miniconda2/bin
        picrust2_env=/PERSONALBIO/Work/Mb/Mb07/.conda/envs/picrust2
    fi
elif [ $place == "Business" ];then
    MetaGenomeDIR=/Business/psn_company/mb03/MetaGenome  ## git 远程仓库位置
    pipline_path=${MetaGenomeDIR}/createDataSet
    database_path=${MetaGenomeDIR}/database/metagenome/geneset
    ## 绘图环境
    miniconda_r=/Business/psn_company/mb03/local/miniconda3/bin
    r36_env=/Business/psn_company/mb03/local/miniconda3/envs/R3.6
    miniconda_picrust=/Business/psn_company/Publicsoftware/PKG/miniconda3/bin
    picrust2_env=/Business/psn_company/Publicsoftware/PKG/miniconda3/envs/picrust2
else
    echo "无法判断你是在南京还是在上海集群";exit
fi

source  $miniconda_r/deactivate


# make Treat group file
nf=`awk -F "\t" 'END{print NF}' treat.tsv`
ntreat=`expr $nf - 4`
#samplelist=$(sed '1d' treat.tsv | cut -f1)
for((i=4;i<$nf;i++));do
    treat="Treat"`expr $i - 3`
    mkdir -p $treat
    map_f="map"`expr $i - 3`".txt"
    awk -F "\t" 'BEGIN{OFS="\t"}{if($'"$i"'!=""){print $1,$2,$3,$'"$i"',$'"$nf"'}}' treat.tsv > $map_f
    awk -F "\t" 'FNR==1{print "SampleID\tSampleName\t",$4}FNR>1{print $1"\t"$1"\t"$4}' $map_f > $treat/group.tsv
    rm $map_f 
done
for((i=4;i<$nf;i++));do
    treat="Treat"`expr $i - 3`
    cd $treat
    source  $miniconda_r/activate  $r36_env
    Rscript ${pipline_path}/mkdata1.R  /PERSONALBIO/work/microbio/m00/project/MetaGenome    # step 1~24
    source $miniconda_picrust/deactivate
    source $miniconda_picrust/activate  $picrust2_env
    gsetFunc_dir=1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes
    python ${pipline_path}/pathway_pipeline.py -i <(sed '1s/KEGG_KO/function/' ${gsetFunc_dir}/KEGG_KO_RC.tsv) \
    -o KEGG_Pathway_RC --no_regroup --map ${database_path}/KEGG_pathways_to_KO.tsv  &
    python ${pipline_path}/pathway_pipeline.py -i <(sed '1s/KEGG_KO/function/' ${gsetFunc_dir}/KEGG_KO_TPM.tsv) \
    -o KEGG_Pathway_TPM --no_regroup --map ${database_path}/KEGG_pathways_to_KO.tsv --skip_minpath &
    python ${pipline_path}/pathway_pipeline.py -i <(sed '1s/KEGG_KO/function/' ${gsetFunc_dir}/KEGG_KO_RPKM.tsv) \
    -o KEGG_Pathway_RPKM --no_regroup --map ${database_path}/KEGG_pathways_to_KO.tsv --skip_minpath  & 
    wait
    echo "KEGG_Pathway Done"
    python ${pipline_path}/pathway_pipeline.py -i <(sed '1s/MetaCyc_EC/function/' ${gsetFunc_dir}/MetaCyc_EC_RC.tsv) \
    -o MetaCyc_Pathway_RC --map ${database_path}/metacyc_pathways_structured_filtered_v24 \
    --regroup_map  ${database_path}/ec_level4_to_metacyc_rxn.tsv &
    python ${pipline_path}/pathway_pipeline.py -i <(sed '1s/MetaCyc_EC/function/' ${gsetFunc_dir}/MetaCyc_EC_TPM.tsv) \
    -o MetaCyc_Pathway_TPM --map ${database_path}/metacyc_pathways_structured_filtered_v24 \
    --regroup_map  ${database_path}/ec_level4_to_metacyc_rxn.tsv --skip_minpath &
    python ${pipline_path}/pathway_pipeline.py -i <(sed '1s/MetaCyc_EC/function/' ${gsetFunc_dir}/MetaCyc_EC_RPKM.tsv) \
    -o MetaCyc_Pathway_RPKM --map ${database_path}/metacyc_pathways_structured_filtered_v24 \
    --regroup_map  ${database_path}/ec_level4_to_metacyc_rxn.tsv --skip_minpath & 
    wait
    echo "MetaCyc_Pathway Done" 
    ## KEGG_L3
    gunzip -c KEGG_Pathway_RC/path_abun_unstrat.tsv.gz > ${gsetFunc_dir}/KEGG_L3_RC_tmp.tsv
    gunzip -c KEGG_Pathway_RPKM/path_abun_unstrat.tsv.gz > ${gsetFunc_dir}/KEGG_L3_RPKM_tmp.tsv
    gunzip -c KEGG_Pathway_TPM/path_abun_unstrat.tsv.gz > ${gsetFunc_dir}/KEGG_L3_TPM_tmp.tsv
    rm -r KEGG_Pathway_RC KEGG_Pathway_RPKM KEGG_Pathway_TPM
    ## MetaCyc
    gunzip -c MetaCyc_Pathway_RC/path_abun_unstrat.tsv.gz > ${gsetFunc_dir}/MetaCyc_Pathway_RC_tmp.tsv
    gunzip -c MetaCyc_Pathway_RPKM/path_abun_unstrat.tsv.gz > ${gsetFunc_dir}/MetaCyc_Pathway_RPKM_tmp.tsv
    gunzip -c MetaCyc_Pathway_TPM/path_abun_unstrat.tsv.gz > ${gsetFunc_dir}/MetaCyc_Pathway_TPM_tmp.tsv
    rm -r MetaCyc_Pathway_RC MetaCyc_Pathway_RPKM MetaCyc_Pathway_TPM
    source  $miniconda_r/deactivate
    source  $miniconda_r/activate  $r36_env
    ### 1.2.1_TaxonAnnoByRead
    mkdir -p 1_seqsProcess/1.2_reads2TaxonAnno/1.2.1_TaxonAnnoByRead
    Rscript ${pipline_path}/TaxonAnnoByReads_default.R
    ### 1.2.2_TaxonAbdByReads
    mkdir -p 1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads
    Rscript ${pipline_path}/taxonAbdTable_default.R
    ### 第二个参数仅用来占位，无任何意义
    Rscript ${pipline_path}/mkdata2.R  /PERSONALBIO/work/microbio/m00/project/MetaGenome  param2
    rm ${gsetFunc_dir}/KEGG_L3_*_tmp.tsv ${gsetFunc_dir}/MetaCyc_Pathway_*_tmp.tsv
    cd ../
done
