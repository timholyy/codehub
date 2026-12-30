argv <- commandArgs(TRUE)
#setwd("C:/Users/lenovo/Desktop")
#argv=c("CPM.txt",".")
if(length(argv)==0){
  cat("\nUSAGE:\n")
  cat("\n\tRscript GSEA.r GSEA.conf\n\n")
  q()
  n
}

conf <- argv[1]

library(clusterProfiler)
library(enrichplot)
library(dplyr)


get_gmt = function(gmt){
    if (gmt != "使用自定义数据集"){
        if(id_type == "Symbol"){
            gmt_file= paste0("Data/",gmt,".symbols.tsv")
        }else{
            gmt_file= paste0("Data/",gmt,".entrez.tsv")
        }
    }else{
        gmt_file<-custom_gmt
    }
    return(gmt_file)
}


main = function(conf){
    if(conf != ""){
        source(conf)
        gmt_file<-get_gmt(gmt)
        df = read.table(fc, sep = "\t", header = T, stringsAsFactors = F, 
            check.names = F, quote = "",)

} else {
        df = read.table( sep = "\t", header = T, stringsAsFactors = F, text=fc,
            check.names = F, quote = "", )
	}
    #
    if(id_type == "Symbol"){
        colnames(df)<-c("Symbol","FC")
        geneList2 <- dplyr::distinct(df,Symbol,.keep_all=TRUE)
    }else{
        colnames(df)<-c("ENTREZID","FC")
        geneList2 <- dplyr::distinct(df,ENTREZID,.keep_all=TRUE)
    }
    
    geneList = geneList2[,2]
    names(geneList) = as.character(geneList2[,1])
    geneList = sort(geneList, decreasing = TRUE)
    df_gmt<-read.gmt(gmt_file)

    gsea <- GSEA(geneList     = geneList,
              TERM2GENE    = df_gmt,
              minGSSize    = minGSSize,
              maxGSSize    = maxGSSize,
              nPerm  =  nPerm,
              pvalueCutoff = pvalueCutoff,
              pAdjustMethod = pAdjustMethod,
              #eps = 1e-40,
              verbose      = FALSE)
    
    write.table(gsea,paste(outdir,"GSEA.tsv",sep="/"),sep="\t",quote = FALSE,row.names=F)
    dir.create(paste(outdir,"picture",sep="/"))
    GSEA_picture=paste(outdir,"picture",sep="/")
    #示例图片
    png(paste(outdir,"example.png",sep="/"),width=720,height=600);
    p1<-gseaplot2(gsea,1,pvalue_table = TRUE);
    print(p1);
    dev.off()
        for (n in 1:plot_num) {
            if (plot_layout == "pdf"){
                pdf(paste(GSEA_picture,paste(sub(":","_",trimws(gsea[,2,drop=FALSE][n,1])),"pdf",sep="."),sep="/"),width=10,height=8);
                p1<-gseaplot2(gsea,n,pvalue_table = TRUE);
                print(p1);
                dev.off()}else if (plot_layout == "png"){
                png(paste(GSEA_picture,paste(sub(":","_",trimws(gsea[,2,drop=FALSE][n,1])),"png",sep="."),sep="/"),width=800,height=640);
                p1<-gseaplot2(gsea,n,pvalue_table = TRUE);
                print(p1);
                dev.off()}else{
                svg(paste(GSEA_picture,paste(sub(":","_",trimws(gsea[,2,drop=FALSE][n,1])),"svg",sep="."),sep="/"),width=10,height=8);
                p1<-gseaplot2(gsea,n,pvalue_table = TRUE);
                print(p1);
                dev.off()}
                }
	setwd(outdir)
        zip("picture.zip","picture",zip="zip")
        unlink("picture",recursive = TRUE)
}
main(conf)
