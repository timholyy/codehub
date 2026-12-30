#!/usr/bin/env bash

# no argv
## shanghai vs nanjing
place=$(echo `pwd` |cut -f2 -d"/")
if [ $place == "PERSONALBIO" ];then
    if [ `whoami | grep -c "^[a-z]"` -gt 0 ];then 
        echo "南京HPC" ;
        bin_Path=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1
    else
        echo "上海HPC" ;
        bin_Path=/PERSONALBIO/Work/Rd/Rd01/Project/MetaDenovo_V1
        # MMSEQS=/PERSONALBIO/Work/Rd/Rd01/.conda/envs/metadenovo_v2/bin/mmseqs
    fi
elif [ $place == "Business" ];then
    bin_Path=/Business/psn_company/Work/Mb/Mb03/project/MetaDenovo_V1
    MMSEQS=/Business/psn_company/mb03/local/miniconda3/envs/metadenovo_v2/bin/mmseqs
    # MOD=/Business/psn_company/Publicsoftware/PKG/MetaGeneMark_linux_64/mgm/MetaGeneMark_v1.mod
    # MetaGeneMark=/Business/psn_company/Publicsoftware/PKG/MetaGeneMark_linux_64/mgm/gmhmmp
else
    echo "无法判断你是在南京还是在上海集群";exit
fi

SEQKIT=${bin_Path}/softwares/seqkit-v2.3.0/seqkit ## 需要更新到最新版本
ProDigal=${bin_Path}/softwares/Prodigal-2.6.3/prodigal
trans=/PERSONALBIO/work/microbio/m00/software/biosoftware/TransGeneScan/run_TransGeneScan.pl
VSEARCH=${bin_Path}/softwares/vsearch-2.22.1-linux-x86_64-static/bin/vsearch
MMSEQS=${bin_Path}/softwares/mmseqs_release-14-7e284/bin/mmseqs

set -euo pipefail
## --------------------------------------------------------------- ##
## update version info
bash ${bin_Path}/bin/update_version2.sh -t version/assembly_genemark_soft.tsv -p "$ProDigal" -n Prodigal
bash ${bin_Path}/bin/update_version2.sh -t version/assembly_genemark_soft.tsv -p "$VSEARCH" -n VSEARCH
bash ${bin_Path}/bin/update_version2.sh -t version/assembly_genemark_soft.tsv -p "$MMSEQS" -n MMseqs
## --------------------------------------------------------------- ##


## TransGeneScan
genemark_DIR=2.4_function_annotation/2.4.1_gene_prediction
nodup_pro_DIR=2.4_function_annotation/2.4.2_non-redundant_proteins
mkdir -p $genemark_DIR  $nodup_pro_DIR
mkdir -p 4_proteins


## 基因预测输入文件 reads组装 蛋白去冗余后的

# Before: 蛋白 -> 去冗余 -> 基因预测 -> 去冗余
# After:  蛋白 -> 基因预测 -> 去冗余
# clust_contigs=2.3_assembly/2.3.3_non-redundant_contigs/non-redundant_contigs.fa
all_contigs=2.3_assembly/2.3.3_all_contigs/all_contigs.fa

## 保存预测得到 基因文件gene; 蛋白文件pro; 预测结果文件gtf，也即不同contigs序列预测到的基因及其基本信息
gene=${genemark_DIR}/genes.fa
pro=${genemark_DIR}/proteins.fa
gtf=${genemark_DIR}/predict.gtf
## 对上述结果处理得到的中间文件
gene_tmp=${genemark_DIR}/genes_predict.fa
pro_tmp=${genemark_DIR}/proteins_predict.fa
# gff=${genemark_DIR}/predict.gff # 临时文件
threads=8


# 1. gene mark
{
    rm -rf TransGeneScan_temp
    [[ -e ${all_contigs} ]] || { echo "Error: input file not found >>>"; }

    # 1.1 分割fasta文件
    "$SEQKIT" split -w 0 -f -s 100000 -O TransGeneScan_temp -j 8  ${all_contigs} 

    # 1.2 基因预测: 基于 Contigs 的fasta文件 调用 transcan 软件 生成 预测得到的gene及其翻译得到的pro，同时给出gff 文件
    cd TransGeneScan_temp
    ls *.part_*.fa | xargs -i -P4  ${trans} -in={} -out=predict.{} -thread=1 
    cd -
} && [[ $PIPESTATUS == 0 ]] && { echo -e "Gene Mark √"; } \
|| { echo -e "Gene Mark error ×" && exit 1; }


# 2.1.预测基因文件处理
## save at gene=2.4_function_annotation/2.4.1_gene_prediction/genes.fa
{
    ls TransGeneScan_temp/*.ffn | xargs -i -P4 sh -c "
    cat {} | sed 's/ # /;/g' \
    | cut -d';' -f1,2,3,4,6 | sed 's/;/_/g;' \
    | awk  '{if(\$1~/^>/){print \"\n\"\$0}else{printf \$0}}END{print }' > {}_tmp 
    " 
    cat TransGeneScan_temp/predict.*.sn >  2.3_assembly/2.3.3_all_contigs/sense_transcripts.list
    cat TransGeneScan_temp/predict.*as  >  2.3_assembly/2.3.3_all_contigs/antisense_transcripts.list
    cat TransGeneScan_temp/predict.*rem >  2.3_assembly/2.3.3_all_contigs/remaining_transcripts.list

    ## 预测基因中间文件
    cat TransGeneScan_temp/*.ffn_tmp | grep -v '^$' | awk '/^>/{print ">gene_"(NR+1)/2" "$1}!/^>/{print $0}' | sed 's/ >/ /' > ${gene_tmp}
    
    # 基因去重复 
    "$VSEARCH" --derep_fulllength ${gene_tmp} --threads ${threads} --output ${gene} --fasta_width 0 --notrunclabels 

    # 统计预测基因的完整度信息 [gene_completeness.tsv]
    awk -v OFS="\t" '$1~"^>"{sub("^>","",$1);sub(".*=","",$2); if($2=="00"){a=0}else{a=1}print  $1,$2,a}' \
    ${gene} | sort -k1V,1 | sed '1igene_id\tpartial\tcompleteness' > ${genemark_DIR}/gene_completeness.tsv

} && [[ $PIPESTATUS == 0 ]] && { echo -e "gene process √"; } \
|| { echo -e "gene process error ×" && exit 1; }



# 2.2.预测蛋白文件处理
## save at pro=2.4_function_annotation/2.4.1_gene_prediction/proteins.fa
## 去冗余蛋白 save at 2.4_function_annotation/2.4.2_non-redundant_proteins/protein_095_rep_seq.fasta
{    
    ls TransGeneScan_temp/*.faa | xargs -i -P4 sh -c "
    cat {} | sed 's/ # /;/g' \
    | cut -d';' -f1,2,3,4,6 | sed 's/;/_/g;' \
    | awk  '{if(\$1~/^>/){print \"\n\"\$0}else{printf \$0}}END{print }' > {}_tmp 
    " 
    ## 预测蛋白中间文件
    cat TransGeneScan_temp/*.faa_tmp | grep -v '^$' | awk '/^>/{print ">gene_"(NR+1)/2" "$1}!/^>/{print $0}' | sed 's/ >/ /' > ${pro_tmp}

    ## 基于去冗余的基因先过滤一遍蛋白文件
    awk 'NR==FNR&&NR%2==1{a[$1]=$1}
    NR!=FNR&&FNR%2==1{if(a[$1]==$1){b=1;print}else{b=0}}
    NR!=FNR&&FNR%2==0{if(b==1)print}' \
    ${genemark_DIR}/genes.fa ${genemark_DIR}/proteins_predict.fa > ${pro} 

    ## 蛋白去冗余
    rm -rf ${nodup_pro_DIR}/protein_095* tmp2

    "$MMSEQS"  easy-linclust ${pro}   ${nodup_pro_DIR}/protein_095  tmp2 \
    -c 0.9 --cov-mode 1 --min-seq-id 0.95 --threads ${threads} --cluster-mode 2  -v 1 

    rm -rf tmp2 ${pro_tmp}
} && [[ $PIPESTATUS == 0 ]] && { echo -e "protein process √"; } \
|| { echo -e "protein process error ×" && exit 1; }


# 2.3.预测信息文件处理 gff -> gtf
{
    cat $gene_tmp|grep ">" |sed 's/>//;s/ /\t/' > ${gtf}_tmp
    cat TransGeneScan_temp/*.gff | grep -v "^#" | sed '/^$/d' | awk -v OFS="\t" '{print $1,$2,$3,$4,$5,$6,$7,$8}' \
    | awk -F "\t" 'FNR==NR{a[$2]=$1}FNR<NR{print $0"\tgene id "a[$1"_"$4"_"$5"_"$7]}' ${gtf}_tmp - \
    |sed '/id $/d' > ${gtf}
    ## 生成 gtf文件
    ## LC_ALL=C grep "^>" ${gene} | sed "s/>//g" |  awk -F" " 'NR==FNR{a[$1]=$1}NR!=FNR{if(a[$10])print}' - ${gtf}_tmp > ${gtf}

    rm -rf ${gtf}_tmp ${gene_tmp}
} && [[ $PIPESTATUS == 0 ]] && { echo -e "gff process √"; } \
|| { echo -e "gff process error ×"&& exit 1; }


#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-# 添加基因预测结果统计文件 #-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

## 基因去冗余后的蛋白得到去冗余后的基因
"$SEQKIT" seq -n -i  ${nodup_pro_DIR}/protein_095_rep_seq.fasta \
| "$SEQKIT" grep -w 0 -f - ${genemark_DIR}/genes.fa \
> ${nodup_pro_DIR}/genes_095.fa

nodup_genes=${nodup_pro_DIR}/genes_095.fa

## 各样本基因预测的统计信息
for sample in `cut -f1 name`;do
    ## 提取个样本的fasta序列
    grep -A1 "${sample}_k141_" ${genemark_DIR}/genes.fa > ${sample}
    ## 基因预测结果统计表
    "$SEQKIT" stat ${sample}  > ${genemark_DIR}/${sample}_gene_stat.xls && rm ${sample}
done


Integrity_genes=`grep -c 'partial=00' ${nodup_genes}`
total_base=`cat ${nodup_genes} | grep -v "^>" | tr -d "rn" | wc -m`
GC_base=`cat ${nodup_genes} | grep -v "^>" | tr -d "rnATNatn" | wc -m`
GC_rate=`awk -v total=$total_base -v GC=$GC_base 'BEGIN{printf "%.2f", GC/total*100}'`

cp ${nodup_genes} nrGeneSet && \
"$SEQKIT" stat nrGeneSet \
| awk -v gc=$GC_rate -v integrity=$Integrity_genes 'NR==1{printf $0"\tGC percent(%)\tIntegrity\n"};NR>1{printf $0"\t"gc"\t"integrity"\n"}' \
> ${nodup_pro_DIR}/genes_095_stat.xls && rm nrGeneSet



## 结果整理
### 预测的总蛋白文件
ln -fs ../2.4_function_annotation/2.4.1_gene_prediction/proteins.fa                         4_proteins/proteins.fa
### proteins_095 去冗余的蛋白集 用于物种注释 与 功能注释
ln -fs ../2.4_function_annotation/2.4.2_non-redundant_proteins/protein_095_rep_seq.fasta    4_proteins/proteins_095.fa

echo "**** gene mark done ****"
## test ok
rm -rf TransGeneScan_temp
