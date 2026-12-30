#!/usr/bin/env Rscript
#suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(ComplexHeatmap)))# pheatmap:::cluster_mat
#suppressWarnings(suppressMessages(library(ape)))
#suppressWarnings(suppressMessages(library(igraph)))
suppressWarnings(suppressMessages(library(rjson)))
suppressMessages(suppressMessages(library(RColorBrewer)))
suppressMessages(suppressMessages(library(circlize)))

main<-function(conf){
  if(conf != ""){
    source(conf)
  }else{
    mapdir <- indir
  }

  jsonfile<-paste0(outdir,"/",database,"_",level,"/data.json")
  result <- fromJSON(file = jsonfile,method="R")
  histogramData <- do.call(rbind, result$histogramData)
  histogramData1<-do.call(rbind, histogramData[,1])
  histogramData2<-do.call(rbind, histogramData[,2])
  histogramData <-data.frame(name=histogramData1,value=histogramData2)
  RFmatrix <-as.data.frame(do.call(rbind, result$matrix))
  topn <-as.data.frame(do.call(rbind, result$topn))
  pred <-as.data.frame(do.call(rbind, result$pred))
  write.table(RFmatrix,paste0(outdir,"/",database,"_",level,"/importance.txt"),sep="\t",quote=F,col.names=F,row.names=F)
  RFmatrix<-NULL
  RFmatrix<-read.table(paste0(outdir,"/",database,"_",level,"/importance.txt"),comment.char = "^",header=T,sep="\t")
  rownames(RFmatrix)<-RFmatrix[,1]
  RFmatrix<-RFmatrix[,-1]
  bfaa<-as.matrix(RFmatrix)
  aa=abs(max(max(bfaa),-min(bfaa)))
  ht = Heatmap(RFmatrix,col=colorRamp2(c(-aa,-aa*3/4,-aa*2/4,-aa*1/4, 0, aa*1/4, aa*2/4, aa*3/4, aa), c(c(brewer.pal(5,"YlOrRd")[c(5,4,3,2)]),c(brewer.pal(5,"YlGnBu")[c(1,2,3,4,5)]))),
             show_column_dend = T,width=1.5, cluster_columns=F,cluster_rows=F,row_names_gp = gpar(fontsize = 6),column_names_gp = gpar(fontsize = 8),
             show_heatmap_legend=T,show_row_dend =F,clustering_method_columns = "average",column_dend_reorder = TRUE,
             row_dend_width = unit(4, "cm"),row_names_side="left",column_names_side = "bottom",name = "Z-score")
  ha2 = rowAnnotation(Importance = anno_barplot(histogramData$value, bar_width = 0.75, gp = gpar(col = "black", fill = "grey"), 
  border =c(Importance= TRUE), which = "row", axis = TRUE),show_annotation_name = T, width = unit(5, "cm"))
  pdf(paste0(outdir,"/",database,"_",level,"/feature_importance.pdf"),height=3+5*TopN/50,width=3+(ncol(RFmatrix)/4),bg="white")
  print(ht + ha2)
  dev.off()
  svg(paste0(outdir,"/",database,"_",level,"/feature_importance.svg"),height=3+5*TopN/50,width=3+(ncol(RFmatrix)/4),bg="white")
  print(ht + ha2)
  dev.off()
  system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",outdir,"/",database,"_",level,"/feature_importance.png ",outdir,"/",database,"_",level,"/feature_importance.pdf"))
  write.table(RFmatrix,paste0(outdir,"/",database,"_",level,"/importance.txt"),sep="\t",quote=F,col.names=T,row.names=T)
  write.table(pred,paste0(outdir,"/",database,"_",level,"/accuracy_results.txt"),sep="\t",quote=F,col.names=F,row.names=F)
# write.table(histogramData,paste0(outdir,"/histogramData.txt"),sep="\t",quote=F,col.names=F,row.names=F)
}


# running----
#args <- commandArgs(TRUE)
#if(length(args) > 0){
#  print("run script offline.")
#  conf <- args[1]
#  main(conf)
#}else{
#  print("run script online.")
#}

