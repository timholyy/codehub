#!/usr/bin/Rscript
library(pheatmap)
argv <- commandArgs(TRUE)
if(length(argv)<2){
	cat("USAGE:\n\t heatmap.R <DE_list> <expression> <sample> <out_prefix>\n")
	quit()
	n
}
#argv=c("DE_mRNA_list","cluster")
#argv=c("list","RPKM","sample")

DE_miR_file <- argv[1]
TPM <- argv[2]
out=argv[4]
cat (argv)
#group=argv[3]
#dg=read.table(group,row.names=2)


miR <- readLines(DE_miR_file)
miR_count=length(miR)
if(miR_count<2){
	cat("\n\n[Warning] oops, just 1 gene in ",DE_miR_file,", we cannot plot this heatmap\n\n")
	q()
	n
}

df <- read.table(TPM, sep = "\t", header = T, stringsAsFactors = F, 
                 check.names = F, quote = "", row.names = 1)
#if(length(argv)==3){
	group=argv[3]
	dg=read.table(group,row.names=2)
	df=df[,rownames(dg)]
#}
df <- log2(df + 1)
#df <- scale(df)
df <- df[rownames(df) %in% miR, ]
ch=560/length(miR)
cw=600/dim(df)[2]
#pdf('heatmap.pdf', width = 10, height = 10, onefile = F)
# annotation_col = data.frame(
                         # group = substr(colnames(df),1,nchar(colnames(df))-2)
                     # )
					 
#annotation_col=data.frame(group = dg[colnames(df),])
#rownames(annotation_col) = colnames(df)

#if(length(argv)==3){
	pdf(paste(out,'.heatmap_group.pdf',sep=""), width = 15, height = 12, onefile = F)
	group=argv[3]
	dg=read.table(group,row.names=2)
	df=df[,rownames(dg)]
	annotation_col=data.frame(group = dg[colnames(df),])
	rownames(annotation_col) = colnames(df)
	pheatmap(df, border_color = NA, 
         color = colorRampPalette(c("green", "black", "red"))(255), 
         scale = "row", cellwidth = cw,cellheight=ch,annotation_col=annotation_col,show_rownames=F
         )
	dev.off()
	png(paste(out,'.heatmap_group.png',sep=""))
	pheatmap(df, border_color = NA,
         color = colorRampPalette(c("green", "black", "red"))(255),
         scale = "row", annotation_col=annotation_col,show_rownames=F
         )
	dev.off()
#}
if(0){
	pdf(paste(out,'.heatmap.pdf',sep=""), width = 12, height = 12, onefile = F)
	pheatmap(df, border_color = NA, 
         color = colorRampPalette(c("green", "black", "red"))(255), 
         scale = "row", cellwidth = cw,cellheight=ch,show_rownames=F
         )
	dev.off()
	png(paste(out,'.heatmap.png',sep=""))
        pheatmap(df, border_color = NA,
         color = colorRampPalette(c("green", "black", "red"))(255),
         scale = "row", show_rownames=F
         )
	dev.off()

}


# library(gplots)
# pdf("a.pdf")
# cc=rep(rainbow(5),each=3)
# heatmap.2((as.matrix(df)),col=redgreen,trace="none",scale = "row",labRow=NULL,ColSideColors=cc)
# dev.off()


