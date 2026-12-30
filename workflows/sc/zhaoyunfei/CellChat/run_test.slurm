#!/bin/bash
#SBATCH -J CellChat
#SBATCH -e CellChat.err
#SBATCH -o CellChat.out


source /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/conda/bin/activate /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/conda/envs/scRNA

for i in mam psp tfu

do 

mkdir -p /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/CellChat/test/${i}

Rscript /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/CellChat/CellChat_v2_single_sample.R --rds /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/CellChat/test/${i}.rds --outdir /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/CellChat/test/${i} --sample ${i} --species Zebrafish 

done
