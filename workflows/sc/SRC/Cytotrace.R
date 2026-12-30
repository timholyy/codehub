#! /usr/bin/Rscript 
# Software:TI tools: CytoTRACE 
# Author: chenzhong
# Version: 0.3.3
# Date: 2023/3/13
# debug: zhong.chen@personalbio.cn

suppressMessages({
library(CytoTRACE)
library(ggplot2)
library(optparse)
library(Seurat)
})

print('debug:zhong.chen@personalbio.cn')
option_list <- list(
  make_option(c('-r','--rds'),help="the path of rds"),
  make_option(c('-m','--matrixtype'),help="counts or data",default = "data"),
  make_option(c('-s','--subsamplesize'),help="subsamplesize of CytoTRACE,example is 3000",default = "F"),
  make_option(c('-c','--subcluster'),help="subcluster",default = "F"),
  make_option(c('-p','--subsample'),help="subsample",default = "F"),
  make_option(c('-g','--subgroup'),help="subgroup",default = "F"),
  make_option(c('-x','--prefix'),help="prefix",default = "test"),
  make_option(c('-i','--ident'),help="celltype or seurat_clusters",default = "seurat_clusters"),
  make_option(c('-o','--outdir'),help="outdir",default = "./test")
)
opt <- parse_args( OptionParser(option_list=option_list) )

rds = opt$rds
ident = opt$ident
matrixtype = opt$matrixtype
subcluster = opt$subcluster
subsample = opt$subsample
subgroup = opt$subgroup
prefix = opt$prefix
outdir = opt$outdir
subsamplesize = opt$subsamplesize
  dir.create(outdir)
  sc <- readRDS(rds)
  if (subcluster != "F"){
  subcluster <- unlist(strsplit(subcluster,split = ","))
  sc <- subset(sc,seurat_clusters %in% subcluster)
  }
  if (subsample != "F"){
  subsample <- unlist(strsplit(subsample,split = ","))
  sc <- subset(sc,sample %in% subsample)
  }
  if (subgroup != "F"){
  subsample <- unlist(strsplit(subgroup,split = ","))
  sc <- subset(sc,sample %in% subgroup)
  }
  mat <- as.matrix(GetAssayData(object = sc, slot = matrixtype))
  if (subsamplesize == "F") {
  results <- CytoTRACE(mat)
  } else {
  subsamplesize <- as.numeric(subsamplesize)
  results <- CytoTRACE(mat,subsamplesize = subsamplesize)
  }
  if (ident == "seurat_clusters") {
  Idents(sc) <- "seurat_clusters"
  cluster.num<-sc$seurat_clusters
  } else if (ident == "celltype") {
  Idents(sc) <- "celltype"
  cluster.num<-sc$celltype
  } else if (ident == "sample") {
  Idents(sc) <- "sample"
  cluster.num<-sc$sample
  } else if (ident == "group") {
  Idents(sc) <- "group"
  cluster.num<-sc$group
  } else {
  print ("no ident")
  q()
  }
  
 
  cluster.num<-as.character(cluster.num)
  names(cluster.num)<-rownames(sc@meta.data)
  levels(cluster.num) <- levels(sc)
  cytocellmeta <- cbind(results$CytoTRACE, results$CytoTRACErank,results$GCS, results$Counts)
  colnames(cytocellmeta) <- c("CytoTRACE","CytoTRACErank","GCS","Counts")
  cytogenemeta <- cbind(results$gcsGenes,results$cytoGenes)
  colnames(cytogenemeta) <- c("gcsGenes","cytoGenes")
  write.table(cbind(rownames(cytocellmeta),cytocellmeta),paste0(outdir,"/",prefix,"CytoTRACE_cellmeta.xls"),sep = "\t",row.names =FALSE)
  write.table(cbind(rownames(cytogenemeta),cytogenemeta),paste0(outdir,"/",prefix,"CytoTRACE_genemeta.xls"),sep = "\t",row.names =FALSE)
  plotCytoTRACE(results, phenotype = cluster.num)
  plotCytoGenes(results, numOfGenes = 10)
  file.copy(from="CytoGenes.pdf",to = paste0(outdir,"/",prefix,".topCytoGenes.pdf"))
  file.copy(from="CytoTRACE_by_Phenotype_Boxplot.pdf",to = paste0(outdir,"/",prefix,".CytoTRACE_by_Phenotype_Boxplot.pdf"))
  file.copy(from="CytoTRACE_plot.pdf",to = paste0(outdir,"/",prefix,".CytoTRACE_plot.pdf"))
  file.remove("CytoGenes.pdf")
  file.remove("CytoTRACE_by_Phenotype_Boxplot.pdf")
  file.remove("CytoTRACE_plot_table.txt")
  file.remove("CytoTRACE_plot.pdf")
  sc1 <- AddMetaData(sc,metadata=cytocellmeta,col.name = colnames(cytocellmeta))
  saveRDS(sc1,paste0(outdir,"/",prefix,"CytoTRACE.rds"))
  cellnumber <- dim(sc1)[2]
  pt_use <- 0.5
  if(cellnumber>1000){ pt_size<-0.4 }
  if(cellnumber>3000){ pt_size<-0.3 }
  if(cellnumber>5000){ pt_size<-0.2 }
  if(cellnumber>7000){ pt_size<-0.1}
  if(cellnumber>9000){ pt_size<-0.05}

  p <- FeaturePlot(sc1, feature='CytoTRACE', reduction='umap', pt.size = pt_size, cols = c("lightgrey","blue"))
  print(p)
  ggsave(paste0(outdir,'/',prefix,'.umap_cytotrace.png'))
  ggsave(paste0(outdir,'/',prefix,'.umap_cytotrace.pdf'))
  
  p <- FeaturePlot(sc1, feature='CytoTRACE', reduction='tsne', pt.size = pt_size, cols = c("lightgrey","blue"))
  print(p)
  ggsave(paste0(outdir,'/',prefix,'.tsne_cytotrace.png'))
  ggsave(paste0(outdir,'/',prefix,'.tsne_cytotrace.pdf')) 
  
  p <- VlnPlot(sc1,features='CytoTRACE',pt.size=pt_size)#, cols=colorplate )
  print(p)
  ggsave(paste0(outdir,'/',prefix,'.vln_cytotrace.png'))
  ggsave(paste0(outdir,'/',prefix,'.vln_cytotrace.pdf'))

  p <- FeaturePlot(sc1, feature='GCS', reduction='umap', pt.size = pt_size, cols = c("lightgrey","blue"))
  ggsave(paste0(outdir,'/',prefix,'.umap_GCS.png'), width=7, height=7)
  ggsave(paste0(outdir,'/',prefix,'.umap_GCS.pdf'), width=7, height=7)

  p <- FeaturePlot(sc1, feature='GCS', reduction='tsne', pt.size = pt_size, cols = c("lightgrey","blue"))
  ggsave(paste0(outdir,'/',prefix,'.tsne_GCS.png'), width=7, height=7)
  ggsave(paste0(outdir,'/',prefix,'.tsne_GCS.pdf'), width=7, height=7)
  
  p <- VlnPlot(sc1,features='GCS',pt.size=pt_size)#,cols=colorplate)
  ggsave(paste0(outdir,'/',prefix,'.vln_GCS.png'))
  ggsave(paste0(outdir,'/',prefix,'.vln_GCS.pdf'))  
#
  p <- FeaturePlot(sc1, feature='Counts', reduction='umap', pt.size = pt_size, cols = c("lightgrey","blue"))
  ggsave(paste0(outdir,'/',prefix,'.umap_Counts.png'))
  ggsave(paste0(outdir,'/',prefix,'.umap_Counts.pdf'))

  p <- FeaturePlot(sc1, feature='Counts', reduction='tsne', pt.size = pt_size, cols = c("lightgrey","blue"))
  ggsave(paste0(outdir,'/',prefix,'.tsne_Counts.png'))
  ggsave(paste0(outdir,'/',prefix,'.tsne_Counts.pdf'))
  
  p <- VlnPlot(sc1,features='Counts',pt.size= pt_size) #cols= colorplate )
  ggsave(paste0(outdir,'/',prefix,"vln_Counts.png"))
  ggsave(paste0(outdir,'/',prefix,"vln_Counts.pdf"))
