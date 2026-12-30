library(dplyr)
library(cowplot)
library(reshape2)
library(Signac)
library(Seurat)
library(GenomeInfoDb)
library(ggplot2)
library(patchwork)
library(JASPAR2020)
library(TFBSTools)
library(future)
library(GenomicRanges)
library(argparser)
library(scales)
set.seed(1234)

# 脚本所在目录（原来写死 /PERSONALBIO/... 绝对路径，改为相对本文件定位）
script_dir <- local({
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(script_dir, "profile.R"))
source(file.path(script_dir, "enrichment.r"))
argv <- arg_parser('debug:zhong.chen@personalbio.cn')
argv <- add_argument(argv,"--input_path",help="the path of cellranger,parent directory of summary file",default = "./")
argv <- add_argument(argv,"--output_path",help="the path of outdir",default = "./")
argv <- add_argument(argv,"--sample_info",help="the path of sample_info")
argv <- add_argument(argv,"--species",help="human,mouse,rat....",default = "human")
argv <- add_argument(argv,"--groupcompare",help="diffpeak's compare group path,default = F,the example is /PERSONALBIO/work/singlecell/s05/czscript/scATAC/1.Signac/script/compare_group.txt",default = "F")
argv <- add_argument(argv,"--dims",help="use cluster number 2:30",default=30)
argv <- add_argument(argv,"--resolution",help="the cluster resolution,default=0.8",default=0.8)
argv <- parse_args(argv)
project_dir = argv$input_path
output_dir = argv$output_path
sample_path = argv$sample_info
species = argv$species
dimnumber = argv$dims
resolu = argv$resolution
compare_group = argv$groupcompare
if(file.exists(output_dir) == F){
dir.create(output_dir)
} else {
print("outdir in exists")
}

if (species == "hsa"){
  print("run_human")
  source(file.path(script_dir, "human_function.R"))
} else if (species == "mmu") {
  print("run_mouse")
  source(file.path(script_dir, "mouse_function.R"))
} else {
  print("暂无此物种")
}