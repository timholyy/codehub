library("optparse")

option_list <- list(
        make_option(c("-i", "--infile"), help="input file, 2 columns, each for sample name and DESeq result"),
        make_option(c("-l", "--log2fc"), help="log2foldchange threshold, default %default",default=1),
        make_option(c("-p", "--pval"), help="p value threshold, default %default",default=0.05),
        make_option(c("-o", "--outdir"), help="output directory, default %default", default="."),
	make_option(c("--height"), help="height of picture, default 2 * depair_number",type="double"),
        make_option(c("--width"), help="width of picture, default 2 * depair_number",type="double"),
	make_option(c("--fontsize_row"), help="fontsize for rownames, default %default",type="double",default=11),
	make_option(c("--fontsize_col"), help="fontsize for colnames, default %default",type="double",default=11),
	make_option(c("--fontsize_number"), help="fontsize of the numbers displayed in cells, default %default",type="double",default=11)
)
opt <- parse_args(OptionParser(option_list=option_list))

##################################################
file=read.table(opt$infile,sep="\t",head=F)
length=c()
all_gene=list()
df=data.frame()
for(i in rownames(file)){
	compare=as.character(file[i,1])
	exp=read.table(as.character(file[i,2]),head=T,row.names=1)
	DEG=subset(exp,pval<opt$pval)
	up=subset(DEG,(log2FoldChange >opt$log2fc))
	down=subset(DEG,(log2FoldChange<(-opt$log2fc)))
	gene=c(rownames(up),rownames(down))
	arc=rep(compare,length(gene))
	length[compare]=length(gene)
	logfc=exp[gene,"log2FoldChange"]
	all_gene[[compare]]=gene
	df=rbind(df,data.frame(arc=arc,gene=gene,logFC=as.character(logfc)))
}


DEG_group=list()
venn=data.frame()
for(i in names(all_gene)){
	for(j in names(all_gene)){
		DEG=intersect((all_gene[[i]]),(all_gene[[j]]))
		venn[i,j]=length(DEG)
		DEG_group[[paste("intersect(",i,",",j,")",sep="")]]=DEG
	}
}

if(is.null(opt$width)){
        opt$width=nrow(file)*2
}
if(is.null(opt$height)){
        opt$height=nrow(file)*2
}

library("pheatmap")
pdf(paste(opt$outdir,'venn_matrix.pdf',sep="/"), width = opt$width, height = opt$height, onefile = F)
pheatmap(venn,display_numbers=T,cluster_rows=F,cluster_cols=F,number_format='%d',fontsize_row=opt$fontsize_row,fontsize_col=opt$fontsize_col,fontsize_number=opt$fontsize_number)
dev.off()
png(paste(opt$outdir,'venn_matrix.png',sep="/"),width = opt$width*70, height = opt$height*70)
pheatmap(venn,display_numbers=T,cluster_rows=F,cluster_cols=F,number_format='%d',fontsize_row=opt$fontsize_row,fontsize_col=opt$fontsize_col,fontsize_number=opt$fontsize_number)
dev.off()
#write.table(venn,paste(outdir,"inner_DEGs_count.txt",sep="/"),sep="\t",quote=F)


