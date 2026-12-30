.libPaths(c("/PERSONALBIO/work/singlecell/s00/software/miniconda3/envs/sc/lib/R/library","/PERSONALBIO/work/singlecell/s00/software/R.library/library"))
library(Seurat)
library(ggplot2)
#rds <- "/PERSONALBIO/work/singlecell/s02/proj_doing/M02/S202212006/03.label/03.sub/Epi/sub.rds"
arg=commandArgs(T)
rds <- arg[1]
outdir <- arg[2]
PRO <- readRDS(rds)
#注意矩阵一定要转置，不然会报错
write.csv(t(as.matrix(PRO@assays$RNA@counts)),file = paste0(outdir,"/matrix.csv"),quote=F)
write.table(PRO@meta.data, paste0(outdir,'/metadata.txt'),sep='\t',quote=F)
