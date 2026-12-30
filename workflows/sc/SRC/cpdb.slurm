#!/bin/bash
#SBATCH -J cpdb
#SBATCH -e cpdb.err
#SBATCH -o cpdb.out
#SBATCH --mem=8G  ###每一万个细胞约需要8G内存，超过3w个细胞请使用downsample参数
python /PERSONALBIO/work/singlecell/s02/software/script/cellphoneDB/cellphoneDB.py \
--rds /PERSONALBIO/work/singlecell/s02/proj_doing/M02/Snj202211006/02.anno/data/T.sub.rds \
--step 1,2,3 \  1表示准备矩阵等输入数据，2表示运行cellphonedb,3画图
--idents seurat \
--cluster C1,C2 \ 如果是seurat cluster，记得前面加上C，记得要是idents指定列中的变量
--sample s1,s2  \样本选择 ，meta.data$sample中的变量
--species hsa \
--prefix cpdb \
--outdir ./test
