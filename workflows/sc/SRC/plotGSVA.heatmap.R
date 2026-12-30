library(Seurat)
library(msigdbr)
library(GSVA)
library(tidyverse)
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(clusterProfiler)
library(pheatmap)
library(optparse)
option_list <- list(
  make_option(c("-r","--rds"), help="rds",default = "/PERSONALBIO/work/singlecell/s05/Analysis/PN20230629055/9.GSVA/Astrocytes_reflect/step2_GSVA/result/trans_gene.rds"),
  make_option(c("-i","--ident"),help="metadata colnames,celltype group sample seurat_clusters",default="celltype"),
  make_option(c("-d","--ident_order"),help="idents order change",default="no"),
  make_option(c("-g","--gmt"),help="gmt filepath or no",default="no"),
  make_option(c("-c","--category"),help="category of msidbr,h,c1,c2,c3.....",default="no"),
  make_option(c("-s","--species"),help="type eg. hsa mmu ..",default="hsa"),
  make_option(c("-o","--outdir"),help="outfile dir",default="./result")
)
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)
rds <- opt$rds
ident <- opt$ident
ident_order <- opt$ident_order
gmt <- opt$gmt
#gmt = "/PERSONALBIO/work/singlecell/s05/czscript/scRNA/tools_GSVAheat/pathway/BIOCARTA_COMP_PATHWAY.v2023.1.Hs.gmt"
category <- opt$category
species <- opt$species
outdir <- opt$outdir
dir.create(outdir)
sc <- readRDS(rds)
DefaultAssay(sc) <- "RNA"
sc <- NormalizeData(sc)
sc <- ScaleData(sc)
Idents(sc) <- ident

if (ident_order == "no") {
  print("don'tchange ident order")
  } else {
  ident_order <- strsplit(ident_order,split = ",")[[1]]
  Idents(sc) <- factor(Idents(sc),levels = ident_order)
}
av <- AverageExpression(sc,assays = "RNA")$RNA
av <- av[rowSums(av)>0,]

if (gmt == "no") {
    if(species == 'hsa'){
        m_df<- msigdbr(species = "Homo sapiens")
    }else if(species == 'mmu'){
        m_df<- msigdbr(species = "Mus musculus")
    }
  if (category == "no") {
    genesets <- m_df %>% dplyr::select(gs_name, gene_symbol) %>% as.data.frame
    geneset <- split(genesets$gene_symbol, genesets$gs_name) 
    path <- gsva(av, geneset, kcdf="Gaussian",method = "gsva")
    path1 <- data.frame(path)
    a = c()
    for (i in 1:length(colnames(path1))){
      tmp <- path1 %>% top_n(path1[,i], n = 5)
      x <- c(a,rownames(tmp)[1:5])
      a <<- x
    }
    path2 = path1[a,]
    write.table(path1,paste0(outdir,"/GSVAresult.xls"),sep = "\t",col.names = NA)
    pheatmap(path2,cluster_rows =T,cluster_cols=F,show_rownames =T,main = "GSVA",filename = paste0(outdir,"/GSVApathway_noscale.png"),width = 8,height=8)
    pheatmap(path2,cluster_rows =T,cluster_cols=F,show_rownames =T,main = "GSVA",filename = paste0(outdir,"/GSVApathway_noscale.pdf"),width = 8,height=8)
    pheatmap(path2,cluster_rows =T,cluster_cols=F,show_rownames =T,scale = "row",main = "GSVA",filename = paste0(outdir,"/GSVApathway_scale_row.png"),width = 8,height=8)
    pheatmap(path2,cluster_rows =T,cluster_cols=F,show_rownames =T,scale = "row",main = "GSVA",filename = paste0(outdir,"/GSVApathway_scale_row.pdf"),width = 8,height=8)
  } else {
    category = toupper(category)
    genesets <- m_df %>% filter(gs_cat == category) %>% dplyr::select(gs_name, gene_symbol) %>% as.data.frame
    geneset <- split(genesets$gene_symbol, genesets$gs_name) 
    path <- gsva(av, geneset, kcdf="Gaussian",method = "gsva")
    path1 <- data.frame(path)
    a = c()
    for (i in 1:length(colnames(path1))){
      tmp <- path1 %>% top_n(path1[,i], n = 5)
      x <- c(a,rownames(tmp)[1:5])
      a <<- x
    }
    path2 = path1[a,]
    write.table(path1,paste0(outdir,"/GSVAresult.xls"),sep = "\t",col.names = NA)
    pheatmap(path2,cluster_rows =T,cluster_cols=F,show_rownames =T,main = "GSVA",filename = paste0(outdir,"/GSVApathway_noscale.png"),width = 8,height=8)
    pheatmap(path2,cluster_rows =T,cluster_cols=F,show_rownames =T,main = "GSVA",filename = paste0(outdir,"/GSVApathway_noscale.pdf"),width = 8,height=8)
    pheatmap(path2,cluster_rows =T,cluster_cols=F,show_rownames =T,scale = "row",main = "GSVA",filename = paste0(outdir,"/GSVApathway_scale_row.png"),width = 8,height=8)
    pheatmap(path2,cluster_rows =T,cluster_cols=F,show_rownames =T,scale = "row",main = "GSVA",filename = paste0(outdir,"/GSVApathway_scale_row.pdf"),width = 8,height=8)
  }
  } else {
    genesets <- read.gmt(gmt)
    geneset = split(genesets$gene, genesets$term)
    path <- gsva(av, geneset, kcdf="Gaussian",method = "gsva")
    path1 <- data.frame(path)
    write.table(path1,paste0(outdir,"/GSVAresult.xls"),sep = "\t",col.names = NA)
    wid = 6
    hei = 6
    if (length(rownames(path1)) < 4 ){
    wid = 3
    hei = 6
    } else if (length(rownames(path1)) < 10   &  length(rownames(path1)) > 3) {
    wid = 6
    hei = 6
    } else if (length(rownames(path1)) < 20   &  length(rownames(path1)) > 9) {
    wid = 9
    hei = 6
    }
    
    
    pheatmap(path1,cluster_rows =T,cluster_cols=F,show_rownames =T,main = "GSVA",filename = paste0(outdir,"/GSVApathway_noscale.pdf"),width = wid,height=hei)
    pheatmap(path1,cluster_rows =T,cluster_cols=F,show_rownames =T,main = "GSVA",filename = paste0(outdir,"/GSVApathway_noscale.png"),width = wid,height=hei)
    pheatmap(path1,cluster_rows =T,cluster_cols=F,show_rownames =T,scale = "row",main = "GSVA",filename = paste0(outdir,"/GSVApathway_scale_row.png"),width = wid,height=hei)
    pheatmap(path1,cluster_rows =T,cluster_cols=F,show_rownames =T,scale = "row",main = "GSVA",filename = paste0(outdir,"/GSVApathway_scale_row.pdf"),width = wid,height=hei)
}
