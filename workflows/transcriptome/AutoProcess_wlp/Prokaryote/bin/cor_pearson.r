#!/usr/bin/Rscript
library("pheatmap")
argv <- commandArgs(TRUE)
if(length(argv)==0){
        cat("\nUSAGE:\n")
        cat("\n\tRscript /homr/R05/Development/CIRCexplorer2_bin/cor_pearson.r <vvi.circRNA_TPM.txt> <vvi>\n\n")
        q()
        n
}


in_file <- argv[1]
out_dir <- argv[2]
pdf=paste(out_dir,".cor_pearson.pdf",sep="")
png=paste(out_dir,".cor_pearson.png",sep="")

 primary_data = read.table(in_file, header=T, com='', sep="\t", row.names=1, check.names=F)
 primary_data = as.matrix(primary_data)
 data = primary_data
 sample_cor = cor(data, method='pearson', use='pairwise.complete.obs')
pdf(pdf,width = 10, height = 10,onefile = F)
 pheatmap(sample_cor,display_numbers=T,cellwidth=500/dim(data)[2],cellheight=500/dim(data)[2])
dev.off()

 png(filename = png,width = 480, height = 480)
 pheatmap(sample_cor,display_numbers=T)
 dev.off() 

gene_cor = NULL
 
