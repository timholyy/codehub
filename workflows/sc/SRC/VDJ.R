### 下机文件解释 https://www.jianshu.com/p/fac5acde1886
### 研究进展 https://www.jianshu.com/p/35ace07eafb0
### 相关概念 https://www.jianshu.com/p/0c47b9731e3d
### 教程 https://ncborcherding.github.io/vignettes/vignette.html
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/color/color.R")
cols = colorls$"NPG"
library(scales)
options(bitmapType='cairo')
library("optparse")
option_list <- list(
#        make_option(c("-i", "--immunetype"), help="the type include BCR TCR")
        make_option(c("-i", "--input"), help="inputdir",default="./")
)
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)
opt <- list(input="/PERSONALBIO/work/singlecell/s04/proj_doing/202401/PN20231126006/SPA2024011932")
library(Seurat)
library(scRepertoire)
library(tidyverse)
library(patchwork)
library(ggsci)
library(circlize)
library(scales)
library(ggraph)
library(cowplot)
WorkDir <- opt$input
WorkDir
WorkDir=paste(WorkDir,"summary/",sep="/")
WorkDir
seurat <- readRDS(paste(WorkDir,"Rds/All_sample_combined.rds",sep="/"))
sample=read.table(paste0(opt$input,"/sample_info.txt"),sep="\t",header=T)
sample_list=c(sample$sample)
sample_group=c(sample$group)
vdjdir=paste(WorkDir,'/',"09_immune",sep="")
if(!file.exists(vdjdir)){
   dir.create(vdjdir)
}
#system('cp -r ./summary/* VdjDir')
configT.list = list()
configB.list = list()
meta <- seurat@meta.data
for (i in sample_list){
        # i="HSIL5"
       if(file.exists(paste0(WorkDir,"/02_cellranger/",i,"/per_sample_outs","/vdj_t"))){
          dftmp = read.csv(paste0(WorkDir,"/02_cellranger/",i,"/per_sample_outs",'/vdj_t/filtered_contig_annotations.csv'))
          #dftmp$barcode = paste0(dftmp$barcode,"_",as.character(which(unique(meta$sample)==i)))
          configT.list[[i]]= dftmp
        #   configT.list
        }
        print(i)
       if(file.exists(paste0(WorkDir,"/02_cellranger/",i,"/per_sample_outs","/vdj_b"))){
          dftmp = read.csv(paste0(WorkDir,"/02_cellranger/",i,"/per_sample_outs",'/vdj_b/filtered_contig_annotations.csv'))
          #dftmp$barcode = paste0(dftmp$barcode,"_",as.character(which(unique(meta$sample)==i)))
          configB.list[[i]]= dftmp
          #diff_genes=tmp$gene
        #   configB.list
        }
        print(i)
}

if(length(configT.list)!=0){
    combinedT<- combineTCR(configT.list, 
                samples = names(configT.list), 
                ID = str_remove(names(configT.list),"[1-9]{1}$"), 
                #ID = c(sample_list),
                cells ="T-AB",
                filterMulti =TRUE
                )
}
if(length(configB.list)!=0){
    combinedB<- combineBCR(configB.list, 
                samples = names(configB.list), 
                ID = str_remove(names(configB.list),"[1-9]{1}$")
                #ID = c(sample_list)
                )
}

#for ( i in c(1:length(sample$sample))){
#    combined[[i]]$barcode = gsub('_NA','',combined[[i]]$barcode)
#}

# plot
#clonetype can use aa/nt/gene/gene+nt
ctype <- "aa"




source("vdj_functions.R")

###########################
#main function
#########################
seuratold=seurat

seurat <- RenameCells(seurat, new.names=str_remove(colnames(seurat),"_[1-9]{1}$"))

if(length(configT.list)!=0){
    outdir <-  paste(vdjdir,"vdj_t",sep="/")
    if(!file.exists(outdir)){
        dir.create(outdir)
    }
    save(combinedT,file=paste0(outdir,"/combinedT.Rdata"))
    PlotCloneT(ctype,combinedT,outdir)
    SeuratCombined(seurat,combinedT,outdir)
}
if(length(configB.list)!=0){
    outdir <- paste(vdjdir,"vdj_b",sep="/")
    outdir
    if(!file.exists(outdir)){
        dir.create(outdir)
    }
    save(combinedB,file=paste0(outdir,"/combinedB.Rdata"))
    PlotCloneB(ctype,combinedB,outdir)
    SeuratCombined(seurat,combinedB,outdir)
}
