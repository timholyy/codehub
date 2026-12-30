#!/usr/bin/Rscript
argv <- commandArgs(TRUE)
#argv=c("-l","Control_vs_Heat","-exp","RPKM.xls","-sample","Control_vs_Heat.sample","-prefix","CS-CK_vs_CS-T")

cat("\n-----------------------------\n[Rscript] DE/heatmap/heatmap.r\n-----------------------------\n")
if(length(argv)<2){
  cat("USAGE:\n\t heatmap.R  -exp <expression> -sample <sample> -prefix <>\n\n")
  cat("    <-exp> TPM/RPKM file\n")
  cat(" <-prefix> outpu file prefix :i.e. heatmap\n")
  cat(" <-sample> [optional] file of list :sample and group, show group name or not, default not show\n\n")
  quit()
  n
}
library(pheatmap)
sample="FALSE"
trend="FALSE"
for(i in seq(1,length(argv),2)){
  if(argv[i]=="-exp"){
    TPM=argv[i+1]
  }
  if(argv[i]=="-sample"){
    sample=argv[i+1]
  }
  if(argv[i]=="-name"){
    name=argv[i+1]
  }
  if(argv[i]=="-prefix"){
    prefix=argv[i+1]
  }
  
}

pdf1=paste(prefix,"heatmap.pdf",sep="")
png1=paste(prefix,"heatmap.png",sep="")
txt=paste(prefix,".heatmap.txt",sep="")

dg=read.table(sample,row.names=2)
df <- read.table(TPM, sep = "\t", header = T, stringsAsFactors = F, 
	      check.names = F, quote = "", row.names = 1)
df <- log2(df + 1)
df_raw<-t(scale(t(df)))
#dim(df_raw)
if(dim(df_raw)[1]<2){
	cat("\n\n[ERROR] no expression data in expression file for gene list\n\n")
	q()
	n
}

annotation_col=data.frame(group = dg[colnames(df_raw),])
rownames(annotation_col) = colnames(df_raw)
scale="row" 
#if(dim(df)[2]<3){
scale="none"
#}
df=df_raw
#head(df,n=2)

  
  Genename=TRUE
  Samplename=TRUE

  ch=2
  cw=2
  png_height=0.02084*dim(df)[1] + 0.34855
  png_width=0.09164*dim(df)[2]+0.43669+0.3

  p=pheatmap(df, border_color = NA,
	color = colorRampPalette(c("green", "black", "red"))(255), 
	scale = scale, fontsize_col=20,
	cellwidth = cw,cellheight=ch,
	annotation_col=annotation_col,
	show_rownames=Genename,show_colnames=Samplename,
	width=50,
	height=100
	)
# dev.off()

  order_row=p[[1]][[3]]
  labels_row=p[[1]][[4]]
  order_col=p[[2]][[3]]
  labels_col=p[[2]][[4]]
  df_tmp=data.frame(Sample=labels_row[order_row])
  df_tmp=cbind(df_tmp,df[labels_row[order_row],labels_col[order_col]])
  write.table(df_tmp,txt,quote=F,sep="\t",row.names=F)



 
  png_width=1.2
  cw=320/dim(df)[2]
  ch=330/dim(df)[1]
  size=300/dim(df)[2]
  if(dim(df)[2]<20){size=15}
  Genename=FALSE
  Samplename=TRUE
  png(png1,width=480*png_width,height=480*png_width)
  pheatmap(df, border_color = NA,
	color = colorRampPalette(c("green", "black", "red"))(255), 
	scale = scale, 
	cellwidth = cw,cellheight=ch,
	annotation_col=annotation_col,fontsize_col=size,
	show_rownames=Genename,show_colnames=Samplename)
  dev.off()
  pdf(pdf1, width = 7*png_width, height = 7*png_width,onefile=F)
  pheatmap(df, border_color = NA, 
	color = colorRampPalette(c("green", "black", "red"))(255), 
	scale = scale, 
	cellwidth = cw,cellheight=ch,
	annotation_col=annotation_col,fontsize_col=size,
	show_rownames=Genename,show_colnames=Samplename)
  dev.off()


