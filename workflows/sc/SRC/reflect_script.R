library(optparse)
library(Seurat)
library(clusterProfiler)
library(reshape2)
library(ggplot2)
library(cowplot)
library(dplyr)
library(tidyr)
library(scales)
library(patchwork)
library(RColorBrewer)
library(paletteer)
library(future)
options(future.globals.maxSize= 1891289600)
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/color/color.R")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/plot.r")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe/stdpipeV3/seurat.plot.R")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/enrichment2.r")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/gdiff.function.r")
colors = colorls$"NPG"
option_list <- list(
  make_option(c("-m","--mainrds"), help="大类rds/主rds"),
  make_option(c("-s","--subrds"),help="subrds,use , split"),
  make_option(c("-o","--out_dir"),help="out_dir",default="./"),
  make_option(c("-t","--type"),help="type eg. hsa mmu ..",default="hsa"),
  make_option(c("-p","--step"),help="need rds or all(rds,umap,marker)",default="rds")
  )
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)
mainrds <- opt$mainrds
subrds <- opt$subrds
out_dir <- opt$out_dir
step <- opt$step
type <- opt$type
#mainrds <- "/PERSONALBIO/work/singlecell/s05/czscript/scRNA/tools_reflect/main.rds"
#subrds <- "/PERSONALBIO/work/singlecell/s05/czscript/scRNA/tools_reflect/sub1.rds,/PERSONALBIO/work/singlecell/s05/czscript/scRNA/tools_reflect/sub2.rds"
#out_dir <- "./test_result"
#step = "other"
#type = "mmu"

seurat_exp_cluster_dir <- out_dir
if(!dir.exists(seurat_exp_cluster_dir)){
    dir.create(seurat_exp_cluster_dir,recursive = T)
}
scall <- readRDS(mainrds)
subrds = strsplit(subrds,split = ",")[[1]]
scuse <- scall
for (i in (1:length(subrds))){
  scsub <- readRDS(subrds[i])
  scuse$barcode <- rownames(scuse@meta.data)
  scsub$barcode <- rownames(scsub@meta.data)
  scuse$celltype <- as.character(scuse$celltype)
  scsub$celltype <- as.character(scsub$celltype)
  meda<- scsub@meta.data
  for (j in (1:length(unique(scsub$celltype)))){
  a <- subset(meda,celltype== unique(scsub$celltype)[j])
  scuse@meta.data[rownames(a),]$celltype <- unique(scsub$celltype)[j]
  print(unique(scuse$celltype))
}
}
scuse$celltype <- factor(scuse$celltype,levels=unique(scuse$celltype))
Idents(scuse) <- "celltype"
saveRDS(scuse,paste0(out_dir,"/reflect.rds"))

if (step == "rds") {
  print("this script run over")
} else {
  run_cluster<-function(immune.combined,seurat_exp_cluster_dir,type,idents ,colors){
    if(!dir.exists(seurat_exp_cluster_dir)){
      dir.create(seurat_exp_cluster_dir,recursive = T)
    }
    DefaultAssay(immune.combined) <- "RNA"
    Idents(immune.combined)<-idents
    immune.combined <- NormalizeData(immune.combined) 
    immune.combined <- ScaleData(immune.combined, feature=rownames(immune.combined),verbose = FALSE)
    markers <- FindAllMarkers(immune.combined, only.pos = FALSE, min.pct = 0.10, logfc.threshold = 0.10)
    all_top10_markers=markers %>%  top_n(n = 50, wt = avg_log2FC) %>%dplyr::distinct(.,gene,.keep_all = T) %>% top_n(n = 10, wt = avg_log2FC)
    height= ceiling(length(all_top10_markers$gene)/5)*3 
    for( clust_num in  unique(Idents(immune.combined))){
      cluster_dir=paste(seurat_exp_cluster_dir,paste("cluster",clust_num,sep="_"),sep="/")
      if(!file.exists(cluster_dir)){
        dir.create(cluster_dir)
      }
      upcluster_dir_enrich=paste(cluster_dir,"enrichment/up",sep="/")
      downcluster_dir_enrich=paste(cluster_dir,"enrichment/down",sep="/")
      if(!file.exists(upcluster_dir_enrich)){dir.create(upcluster_dir_enrich,recursive =TRUE)}
      if(!file.exists(downcluster_dir_enrich)){dir.create(downcluster_dir_enrich,recursive =TRUE)}
      cluster_markers=subset(markers,cluster==clust_num)
      rownames(cluster_markers)<-cluster_markers$gene
      if(nrow(cluster_markers)>1){
        #genelist=cluster_markers$gene
        up =subset(cluster_markers,p_val < 0.05 & avg_log2FC > 0.25)
        down =subset(cluster_markers,p_val < 0.05 & avg_log2FC < -0.25)
        upgenelist=up$gene
        downgenelist=down$gene
        try(enrichment(species=type,outDir=upcluster_dir_enrich,geneList=upgenelist))
        try(enrichment(species=type,outDir=downcluster_dir_enrich,geneList=downgenelist))
        write.table(cluster_markers,paste(cluster_dir,paste("cluster",clust_num,"markers.xls",sep="_"),sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
        top10_markers=cluster_markers %>%  top_n(n = 10, wt = avg_log2FC)
        VlnPlot(immune.combined, features = top10_markers$gene,pt.size = 0 ,ncol=5,cols=colors)
        
        ggsave(paste(cluster_dir,"top10_vilion.pdf",sep="/"),width =20,height = height,bg='#ffffff')
        ggsave(paste(cluster_dir,"top10_vilion.png",sep="/"),width =20,height = height,bg='#ffffff')
        
        FeaturePlot(immune.combined, features = top10_markers$gene, min.cutoff = "q9",ncol=5,order=T,cols=c("lightgrey", "red"))
        ggsave(paste(cluster_dir,"top10_umap.pdf",sep="/"),width = 20,height = height,bg='#ffffff')
        ggsave(paste(cluster_dir,"top10_umap.png",sep="/"),width = 20,height = height,bg='#ffffff')
        DotPlot(immune.combined, features = rev(unique(top10_markers$gene)))
        ggsave(paste(cluster_dir,"top10_dotplot.pdf",sep="/"),width = 15,height = height,bg='#ffffff')
        ggsave(paste(cluster_dir,"top10_dotplot.png",sep="/"),width = 15,height = height,bg='#ffffff')
        gc(TRUE)
      }
    }
    write.table(markers,paste(seurat_exp_cluster_dir,"allmarkers.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
    return(markers)
  }
  DefaultAssay(scuse) <- "RNA"
  scuse <- NormalizeData(scuse)
  scuse <- ScaleData(scuse)
  markers <- run_cluster(scuse,seurat_exp_cluster_dir =paste0(out_dir,"/Diff_Cluster"),type = type, idents = "celltype",colors)
  Seurat.Plot(scuse,colors=colors,seurat_exp_cluster_dir=out_dir,markers=markers)
  sample_list=unique(scuse$sample)
  p1 = plot.clusters.group(data = scuse,clusters =  "celltype", xlab = "Cluster number", log =TRUE, group = "group",legend.title = "Group",widths = c(3,1),color = colors)
  ggsave(p1,filename = paste(out_dir,"Cluster_group_percent.pdf",sep = "/"))
  ggsave(p1,filename = paste(out_dir,"Cluster_group_percent.png",sep = "/"))
  p2 = plot.clusters.group(data = scuse,clusters =  "celltype", xlab = "Cluster number", log =TRUE, group = "sample",legend.title = "Sample",widths = c(3,1),color = colors)
  ggsave(p2,filename = paste(out_dir,"Cluster_sample_percent.pdf",sep = "/"))
  ggsave(p2,filename = paste(out_dir,"Cluster_sample_percent.png",sep = "/"))
  groupDiffAuto(scuse,opt$out_dir,"celltype",opt$type)
}