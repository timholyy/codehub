#!/usr/bin/env bash

miniconda_r=/PERSONALBIO/work/microbio/m00/software/biosoftware/miniconda3/bin
r36_env=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/envs/R3.6.1
salmon=/PERSONALBIO/work/microbio/m00/software/biosoftware/salmon/salmon
cluster=2.4_function_annotation/2.4.2_non-redundant_proteins/protein_095_cluster.tsv
contigs=5_contigs/contigs.fa
genes=2.4_function_annotation/2.4.1_gene_prediction/genes.fa
out=6_abundance
path1=/PERSONALBIO/work/microbio/m00/software/pipline/MetaTrans
threads=8

source ${miniconda_r}/deactivate
source ${miniconda_r}/activate ${r36_env}
set -euxo pipefail

index=${out}/index

#if [ ! -s ${out}/contigs_tpm.xls ];
#then

#    mkdir -p ${index}

#    ${salmon} index -p ${threads} -t ${contigs} -i ${index} > ${index}/contigs_index.log 2>&1

#    cut -f2 name | xargs -P ${threads} -i sh -c "mkdir -p ${out}/{}_salmon_out/; ${salmon} quant --meta --minScoreFraction=0.55 -o ${out}/{}_salmon_out \
#        -i ${index} -l A --validateMappings -1 2_cleandata/{}_clean_R1.fq -2 2_cleandata/{}_clean_R2.fq -p 2 > ${out}/{}_salmon_contigs.log 2>&1 "

#    ${salmon} quantmerge --quants $(cut -f2 name | sed 's/^/6_abundance\//;s/$/_salmon_out/' | xargs) \
#        --names $(cut -f2 name | xargs) -o ${out}/contigs_tpm.xls > ${out}/quantmerge.log 2>&1

#    cut -f2 name | xargs -P ${threads} -i rm -r ${out}/{}_salmon_out

#    rm -rf ${out}/index

#fi

if [[ ! -s ${out}/*.quant.sf ]]||[[ `cat name | wc -l` -ne `ls ${out}/*.quant.sf | wc -l` ]];
then
    ${salmon} index  -p ${threads} -t ${genes} -i ${index} > ${out}/genes_index.log 2>&1

    cut -f2 name | xargs -P ${threads} -i sh -c "mkdir -p ${out}/{}_salmon_out/; ${salmon} quant --meta --minScoreFraction=0.55 -o ${out}/{}_salmon_out \
        -i ${index} -l A --validateMappings -1 2_cleandata/{}_clean_R1.fq.gz -2 2_cleandata/{}_clean_R2.fq.gz -p 2 > ${out}/{}_salmon_genes.log 2>&1 "

    cut -f2 name | xargs -P ${threads} -i mv ${out}/{}_salmon_out/quant.sf ${out}/{}.quant.sf

    cut -f2 name | xargs -P ${threads} -i rm -r ${out}/{}_salmon_out

    rm -rf ${out}/index
fi

if [ ! -s ${out}/genes_non-redundant_tpm.xls ];
then
    cat $cluster | awk '{print $2"\tT"$1}' > ${cluster}_tmp 
    Rscript ${path1}/tpm.R ${cluster}_tmp ${out}/
    sed -i 's/Tgene/gene/g' ${out}/genes_non-redundant_tpm.xls
    rm ${cluster}_tmp
fi

mkdir -p 2.6_gene_abundance

cat  ${out}/genes_non-redundant_tpm.xls|sed '1s/^/#ProteinID /' | \
    cut -d" " -f1-$[$[`cat name | wc -l`]+1] | \
    tr " " "\t" | sed "s/abundance\.//g" \
    > 2.6_gene_abundance/protein_095_depth.tsv

cp ${out}/contigs_tpm.xls 2.6_gene_abundance/contigs_depth.tsv

cp ${out}/*.quant.sf 2.6_gene_abundance/

#if [ -s 2.6_gene_abundance/contigs_depth.tsv ];then
#    mkdir -p 2.5_contigs_annotation/2.5.3_taxa_table2
#    awk -F"\t" -v OFS="\t" 'NR==FNR{a[$1]=$NF}
#        NR!=FNR&&FNR==1{print $0,"taxonomy"}
#        NR!=FNR&&FNR!=1{print $0,a[$1]}' \
#        2.5_contigs_annotation/2.5.1_LCA/contigs2taxonomy.tsv \
#        2.6_gene_abundance/contigs_depth.tsv \
#        > 2.5_contigs_annotation/2.5.3_taxa_table2/otu_table2.xls
#fi

## test ok
mkdir -p complete
touch complete/tpm.ok
