source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/gdiff.function.r")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/enrichment2.r")
#绘图
PlotGsea = function(gsea_Wnt_NRVC = gsea_Wnt_NRVC,i = i){
            p6 <-myenrichplot::gseaplot2(gsea_Wnt_NRVC,i,
                  #title = gsea_Wnt_NRVC$Description[i],
                  color = "#FA5860", #设置线条颜色
                  base_size = 12, #设置字体大小
                  rel_heights = c(1.5, 0.2), # 设置三组图的比例
                  subplots = 1:2, #设置需要显示的图，如c(1,2)
                  pvalue_table = FALSE, #设置显示p值

                  ES_geom = "line" #还有一种'dot'的点图
                  )
            g = sample(gsea_Wnt_NRVC[[gsea_Wnt_NRVC$ID[i]]],10,replace = T)
            p6[[1]] = p6[[1]]+ geom_gsea_gene(g, geom=ggrepel::geom_text_repel)
            return(p6)
}

RunGsea <- function(PRO=PRO,colname=colname,gmt=gmt,outdir=outdir,pathways=pathways){
    library(fgsea)
    library(dplyr)
    library(Seurat)
    library(ggplot2)
    library(dplyr)
    library(presto)
    library(enrichplot)
    library(pheatmap)
    library(clusterProfiler)
    library(future)
    library(dplyr)
    options(future.globals.maxSize= 1891289600)
    print(gmt) 
    db <- read.gmt(gmt) 
    gseall <- list()
    nesall <- data.frame(var1="",var2="")[-1,]
    Idents(PRO) <- PRO@meta.data[,colname]
    
    #for 循环富集Diff_Group文件夹中的差异基因
    for(group in list.dirs(path = paste0(outdir,"/Diff_Group"),recursive = FALSE)){
        for(cctype in list.dirs(path = group,recursive = FALSE)){
            ctype <- gsub("cluster","",basename(cctype))
            gseaoutdir <- paste0(outdir,"/gsea/",ctype)
            if(!file.exists(gseaoutdir)){
                dir.create(gseaoutdir,recursive = TRUE)
            }
            print(cctype)
            genedf <- read.table(paste0(cctype,"/diff_gene.xls"))
    	    ## 2.命名
            geneList= genedf$avg_log2FC
    	    names(geneList) = rownames(genedf)
    	    ## 3.排序很重要
    	    geneList = sort(geneList, decreasing = TRUE)
    	    write.csv(as.data.frame(geneList),file = paste0(gseaoutdir,'/',ctype,'.gsea.genelist.csv'),quote=F)
            ##GSEA 富集分析
    	    gsea_Wnt_NRVC <- GSEA(geneList, TERM2GENE = db, verbose=FALSE, pvalueCutoff = 1,eps=1e-10)
            gsea_Wnt_NRVC@result$celltype <- ctype
    	    write.csv(gsea_Wnt_NRVC@result,file = paste0(gseaoutdir,'/',ctype,'.gsea.result.csv'),quote=F)

            #4选择当前细胞类型的top10 pathway
            cnes <- gsea_Wnt_NRVC@result %>% arrange(desc(NES)) %>% dplyr::select(ID,celltype,NES) %>% as.data.frame()
            top10path <- gsea_Wnt_NRVC@result$ID[1:min(dim(cnes)[1],10)]
	    nesall <- rbind(nesall,cnes)

            for(pathway in top10path){
                p6 =PlotGsea(gsea_Wnt_NRVC,which(gsea_Wnt_NRVC$ID==pathway)[1])
                pdf(paste0(gseaoutdir,"/",ctype,".",pathway,".pdf"),width = 8,height = 6)
                print(p6)
                dev.off()
            }
            ##指定通路绘图
            pathdir <- paste0(gseaoutdir,"/pathways")
            if (!(file.exists(pathdir))){
                dir.create(pathdir)
            }
            for(pathway in pathways){
                print(pathway)
                if(pathway %in% gsea_Wnt_NRVC$ID){
                    p6 =PlotGsea(gsea_Wnt_NRVC,which(gsea_Wnt_NRVC$ID==pathway)[1])
                    pdf(paste0(pathdir,"/",ctype,".",pathway,".pdf"),width = 8,height = 6)
                    print(p6)
                    dev.off()
                }
            }
            write.csv(gsea_Wnt_NRVC@result[gsea_Wnt_NRVC@result$ID %in% pathways,],file = paste0(pathdir,'/',ctype,'.gsea.result.csv'),quote=F)
            gseall[[ctype]] <- gsea_Wnt_NRVC
        }
    }
    
    ##nesall为所有细胞汇总的结果 选择每个细胞类型top10 和tail10 通路绘制热图
    write.csv(nesall,file = paste0(outdir,"/gsea/",'allcelltype.gsea.cluster.csv'),quote=F)
    head(nesall)
    colnames(nesall) <- c("pathway","celltype","NES")
    ## 每个细胞类型top10 pathway select
    #plotopdf <- nesall%>% group_by(celltype) %>% do(head(., n = 10)) %>% as.data.frame()
    plotopdf <- nesall%>% group_by(celltype) %>% top_n(n=10,wt=NES) %>% as.data.frame()
    plotopdf <- dcast(plotopdf,pathway~celltype)
    rownames(plotopdf) <- plotopdf[,"pathway"]
    plotopdf <- plotopdf[,-1]
    plotopdf[is.na(plotopdf)] <- 0
    ## 每个细胞类型low10 pathway select
    plotlowdf <- nesall%>% group_by(celltype) %>% top_n(n=-10,wt=NES) %>% as.data.frame()
    plotlowdf <- dcast(plotlowdf,pathway~celltype)
    rownames(plotlowdf) <- plotlowdf[,"pathway"]
    plotlowdf <- plotlowdf[,-1]
    plotlowdf[is.na(plotlowdf)] <- 0

    paletteLength <- 300
    if(min(plotopdf)>=0){
        myColor <- colorRampPalette(c("white", "#C93F3E"))(paletteLength)
        myBreaks <- c(seq(min(plotopdf), max(plotopdf), length.out=floor(paletteLength/2)))
    }else{
        myColor <- colorRampPalette(c("#0273C1","white", "#C93F3E"))(paletteLength)
        myBreaks <- c(seq(min(plotopdf), 0, length.out=ceiling(paletteLength/2) + 1),
                 seq(max(plotopdf)/paletteLength, max(plotopdf), length.out=floor(paletteLength/2)))
    }

    if(min(plotlowdf)<=0){
        lmyColor <- colorRampPalette(c("#C93F3E","white"))(paletteLength)
        lmyBreaks <- c(seq(min(plotlowdf), max(plotlowdf), length.out=paletteLength))
    }else{
        lmyColor <- colorRampPalette(c("#0273C1","white", "#C93F3E"))(paletteLength)
        lmyBreaks <- c(seq(min(plotlowdf), 0, length.out=ceiling(paletteLength/2) + 1),
                 seq(max(plotlowdf)/paletteLength, max(plotlowdf), length.out=floor(paletteLength/2)))
    }
    #绘制每个细胞类型top10 和tail10富集的通路heatmap
    p <- pheatmap(plotopdf,scale = "row",color=myColor, breaks=myBreaks,fontsize_row = 5,cluster_cols = FALSE,cluster_rows=TRUE)
    ggsave(p,file=paste0(outdir,"/","top10.heatmap.pdf"))
    print(plotlowdf)
    p1 <- pheatmap(plotlowdf,scale = "row",color=lmyColor, breaks=lmyBreaks,fontsize_row = 5,cluster_cols = FALSE,cluster_rows=TRUE)
    ggsave(p1,file=paste0(outdir,"/","low10.heatmap.pdf")) 

    save(gseall,file=paste0(outdir,"/","gsea.rdata"))
}

options(bitmapType='cairo')
library("optparse")
option_list <- list(
        make_option(c("-r", "--rds"), help="rds 对象"),
        make_option(c("-n", "--colname"), help=" the colnames of include celltype infomatics in sce@meta.data "),
        make_option(c("-c", "--cmpfile"), help=" compare file "),
        make_option(c("-g", "--gmtfile"), help="gmt"),
        make_option(c("-t", "--celltype"), help="select specific celltype for gsea",default="all"),
        make_option(c("-o", "--outdir"), help="outdir "),
        make_option(c("-s", "--species"), help="物种类型"),
        make_option(c("-l", "--log2FC"), help="gene fileter thresload in diff.gene.xls,use in FinaMarkers",default =0.01),
        make_option(c("-p", "--pathways"), help="plot pathways,split by ,",default = 'no')
)
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)
outdir <- opt$outdir
pathways <- unlist(strsplit(opt$pathways,split=","))
PRO = readRDS(opt$rds)

if(!file.exists(outdir)){
    dir.create(outdir)
}


DefaultAssay(PRO) <- "RNA"
if(opt$celltype !="all"){
        Idents(PRO) <- PRO@meta.data[,opt$colname]
        PRO <- subset(PRO,idents=unlist(strsplit(opt$celltype,split=",")))
        PRO <- NormalizeData(PRO)
}
if(!file.exists(paste0(outdir,"/Diff_Group/"))){
    groupDiffSpeci(PRO,opt$outdir,opt$colname,opt$cmpfile,opt$species,opt$log2FC)
}
RunGsea(PRO=PRO,colname = opt$colname,gmt=opt$gmtfile,outdir=outdir,pathways=pathways)
