source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/gdiff.function.r")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/enrichment2.r")
library(Seurat)
options(bitmapType='cairo')
library("optparse")
library(dplyr)

option_list <- list(
  make_option(c("-r", "--rds"), help="",default="All_sample_combined.rds"),
  make_option(c("-o","--out"),help="out dir",default="gsva_out"),
  make_option(c("-n","--cellcol"),help="colnames of include celltype info",default="celltype"),
  make_option(c("-c","--cmpfile"),help="group info file"),
  make_option(c("-s","--species"),help="species for enrichment"),
  make_option(c("-l","--log2FC"),help="threshold of avg_log2FC",default=0.25)
)
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

#cmpfile <- "./cmp.txt"
#PRO <- readRDS("/PERSONALBIO/work/singlecell/s02/proj_doing/M02/S202212006/03.label/02.lable/rename_seuratobj.rds")
PRO <- readRDS(opt$rds)
unique(PRO@active.ident)
DefaultAssay(PRO) <- "RNA"
PRO <- NormalizeData(PRO)
groupDiffSpeci(PRO,opt$out,opt$cellcol,opt$cmpfile,opt$species,opt$log2FC)
