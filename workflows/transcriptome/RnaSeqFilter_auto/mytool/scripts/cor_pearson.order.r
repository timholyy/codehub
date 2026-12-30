#!/usr/bin/Rscript
argv <- commandArgs(TRUE)
#setwd("C:/Users/lenovo/Desktop")
#argv=c("CPM.txt",".")
if(length(argv)==0){
  cat("\nUSAGE:\n")
  cat("\n\tRscript /homr/R05/Development/CIRCexplorer2_bin/cor_pearson.r <vvi.circRNA_TPM.txt> <outdir>\n\n")
  q()
  n
}

library("pheatmap")
library("dplyr")

in_file <- argv[1]
out_dir <- argv[2]
if(length(argv)>=3){
    order_str=argv[3:length(argv)]
}
pdf=paste(out_dir,"/cor_pearson.pdf",sep="")
png=paste(out_dir,"/cor_pearson.png",sep="")
txt=paste(out_dir,"/cor_pearson.txt",sep="")

primary_data = read.table(in_file, header=T, com='', sep="\t", row.names=1, check.names=F)
if(exists("order_str")){
    print(order_str)
    primary_data<-primary_data %>% select(order_str)
}



fc=15
cw=2.5*fc
n=dim(primary_data)[2]
png_fc=0.07819*n+0.35

#primary_datad = read.table(in_file, header=T, com='', sep="\t", row.names=1, check.names=F)
#primary_data=primary_datad
#  if(n<13){
#    primary_data=primary_data[,c(1:n)]
#    }else{
#      for(i in c(13:n)) {
#        primary_data[,i]=primary_datad[,1]
#      }
#  }
  
primary_data = as.matrix(primary_data)
data = primary_data
sample_cor = cor(data, method='pearson', use='pairwise.complete.obs')
txtdata=cbind(rownames(sample_cor),sample_cor)
colnames(txtdata)[1]="Sample"
write.table(txtdata,txt,quote=F,sep="\t",row.names=F)

png(filename = png,width = 480*png_fc, height = 480*png_fc)
pheatmap(sample_cor,display_numbers=T,
cluster_rows=F,
cluster_cols=F,
         cellwidth=cw,cellheight=cw,
         fontsize=fc)
dev.off() 

pdf(pdf,width = 7*png_fc, height = 7*png_fc,onefile = F)
pheatmap(sample_cor,display_numbers=T,
cluster_rows=F,
cluster_cols=F,
         cellwidth=cw,cellheight=cw,
         fontsize=fc)

dev.off()
