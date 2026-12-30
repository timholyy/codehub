run_copykat = function(seu.obj){
    library(Seurat)
    library(tidyverse)
    source('/PERSONALBIO/work/singlecell/s01/script/copykat_debug.R')
    
    seu.obj = readRDS(seu.obj)
    obj.counts <- as.matrix(seu.obj@assays$RNA@counts)
    
    copykat.test <- copykat(rawmat=obj.counts, 
                        id.type="S", 
                        cell.line="no", 
                        ngene.chr=5, 
                        win.size=25, 
                        KS.cut=0.15, 
                        sam.name="tissue", 
                        distance="euclidean", 
                        n.cores=8)
    pred.test <- data.frame(copykat.test$prediction)
    CNA.test <- data.frame(copykat.test$CNAmat)
    my_palette <- colorRampPalette(rev(RColorBrewer::brewer.pal(n = 3, name = "RdBu")))(n = 999)
    chr <- as.numeric(CNA.test$chrom) %% 2+1
    rbPal1 <- colorRampPalette(c('black','grey'))
    CHR <- rbPal1(2)[as.numeric(chr)]
    chr1 <- cbind(CHR,CHR)
    rbPal5 <- colorRampPalette(RColorBrewer::brewer.pal(n = 8, name = "Dark2")[2:1])
    com.preN <- pred.test$copykat.pred
    pred <- rbPal5(2)[as.numeric(factor(com.preN))]
    cells <- rbind(pred,pred)
    col_breaks = c(seq(-1,-0.4,length=50),seq(-0.4,-0.2,length=150),seq(-0.2,0.2,length=600),seq(0.2,0.4,length=150),seq(0.4, 1,length=50))
       
    pdf('figure1.pdf',height = 8,width = 8)
    heatmap.3(t(CNA.test[,4:ncol(CNA.test)]),dendrogram="r", distfun = function(x) parallelDist::parDist(x,threads =4, method = "euclidean"), 
          hclustfun = function(x) hclust(x, method="ward.D2"),
          ColSideColors=chr1,RowSideColors=cells,Colv=NA, Rowv=TRUE,
          notecol="black",col=my_palette,breaks=col_breaks, 
          keysize=1, density.info="none", trace="none",key=TRUE,
          cexRow=0.1,cexCol=0.1,cex.main=1,cex.lab=0.1,
          symm=F,symkey=F,symbreaks=T,cex=1, cex.main=4, margins=c(10,10))
    legend("topright", paste("pred.",names(table(com.preN)),sep=""), pch=15,col=RColorBrewer::brewer.pal(n = 8, name = "Dark2")[2:1], cex=0.6, bty="n")
    dev.off()
    
    
    tumor.cells <- pred.test$cell.names[which(pred.test$copykat.pred=="aneuploid")]
    tumor.cells = gsub('-','.',tumor.cells)
    tumor.mat <- CNA.test[, colnames(CNA.test) %in% tumor.cells]
    hcc <- hclust(parallelDist::parDist(t(tumor.mat),threads =4, method = "euclidean"), method = "ward.D2")
    hc.umap <- cutree(hcc,2)
    
    pdf('figure2.pdf',height= 8,width = 8)
    rbPal6 <- colorRampPalette(RColorBrewer::brewer.pal(n = 8, name = "Dark2")[3:4])
    subpop <- rbPal6(2)[as.numeric(factor(hc.umap))]
    cells <- rbind(subpop,subpop)
    heatmap.3(t(tumor.mat),dendrogram="r", distfun = function(x) parallelDist::parDist(x,threads =4, method = "euclidean"), 
              hclustfun = function(x) hclust(x, method="ward.D2"),
              ColSideColors=chr1,RowSideColors=cells,Colv=NA, Rowv=TRUE,
              notecol="black",col=my_palette, key=TRUE,#breaks=col_breaks,
              keysize=1, density.info="none", trace="none",
              cexRow=0.1,cexCol=0.1,cex.main=1,cex.lab=0.1,
              symm=F,symkey=F,symbreaks=T,cex=1, cex.main=4, margins=c(10,10))
    legend("topright", c("c1","c2"), pch=15,col=RColorBrewer::brewer.pal(n = 8, name = "Dark2")[3:4], cex=0.9, bty='n')
    dev.off()


    #### back to seurat.obj
    standard10X = function(dat,nPCs=50,res=1.0,verbose=FALSE){
    srat = CreateSeuratObject(dat)
    srat = NormalizeData(srat,verbose=verbose)
    srat = ScaleData(srat,verbose=verbose)
    srat = FindVariableFeatures(srat,verbose=verbose)
    srat = RunPCA(srat,verbose=verbose)
    srat = RunTSNE(srat,dims=seq(nPCs),verbose=verbose)
    srat = FindNeighbors(srat,dims=seq(nPCs),verbose=verbose)
    srat = FindClusters(srat,res=res,verbose=verbose)
    return(srat)
    }

    tissue <- standard10X(obj.counts, nPCs=30, res=0.4)
    a = names(hc.umap)
    b = gsub('.1','-1',a)
    names(hc.umap) = b
    tissue@meta.data$copykat.tumor.pred <- rep("normal", nrow(tissue@meta.data))
    tissue@meta.data$copykat.tumor.pred[rownames(tissue@meta.data) %in% names(hc.umap[hc.umap==1])] <- "tumor cluster 1"
    tissue@meta.data$copykat.tumor.pred[rownames(tissue@meta.data) %in% names(hc.umap[hc.umap==2])] <- "tumor cluster 2"

    DimPlot(tissue, group.by = "copykat.tumor.pred")
    ggsave("umap1_copykat.pdf",width =7, height = 5)
    ggsave("umap1_copykat.png",width =7, height = 5)
    saveRDS(tissue, file = "copykat_Result.rds")
}

