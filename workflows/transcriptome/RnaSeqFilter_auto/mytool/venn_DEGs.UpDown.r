#!/usr/bin/Rscript
library("optparse")

option_list <- list(
        make_option(c("-i", "--infile"), help="input file, 2 columns, each for sample name and DESeq result"),
        make_option(c("-l", "--log2fc"), help="log2foldchange threshold, default %default",default=1),
        make_option(c("-p", "--pval"), help="p value threshold, default %default",default=0.05),
	make_option(c("-s", "--split"), action="store_true",help="split up and down"),
        make_option(c("-o", "--outdir"), help="output directory, default %default", default=".")
)
opt <- parse_args(OptionParser(option_list=option_list,add_help_option = T))

if(is.null(opt$split)){
    opt$split="FALSE"
}
##################################################

library(VennDiagram)


DEGs=list()
DEGs_up=list()
DEGs_down=list()

file=read.table(opt$infile,sep="\t",head=F)
for(i in rownames(file)){
	DEG_group=as.character(file[i,1])
	DEG_file=as.character(file[i,2])
	all_gene=read.table(DEG_file,sep="\t",head=T,row.names=1)
	DEG=subset(all_gene,(abs(log2FoldChange)>opt$log2fc)&(pval<opt$pval))
	DEG_list=rownames(DEG)
	DEGs[[DEG_group]]=DEG_list
	if(opt$split){
		DEG_up=subset(all_gene,(log2FoldChange>opt$log2fc)&(pval<opt$pval))
		DEG_down=subset(all_gene,(log2FoldChange<(-opt$log2fc))&(pval<opt$pval))

		DEG_list_up=rownames(DEG_up)
		DEG_list_down=rownames(DEG_down)
		DEGs_up[[DEG_group]]=DEG_list_up
		DEGs_down[[DEG_group]]=DEG_list_down
	}
}

#names(DEGs)

f2 <- c("deepskyblue3", "firebrick3")
f3 <- c("firebrick3", "limegreen", "deepskyblue3")
f4 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1")
f5 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple")
f6=c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple","green")
f <- list(f2, f3, f4, f5, f6)

if(opt$split){
    list<-c("DEGs_up","DEGs_down")
}else{
    list<-"DEGs"
}

for(i in list){
    name=names(get(i))
    if(i=="DEGs"){
        pdf<-paste(opt$outdir,"venn.pdf",sep="/")
        png<-paste(opt$outdir,"venn.png",sep="/")
    }else if(i=="DEGs_up"){
        pdf<-paste(opt$outdir,"venn.up.pdf",sep="/")
        png<-paste(opt$outdir,"venn.up.png",sep="/")
    }else{
        pdf<-paste(opt$outdir,"venn.down.pdf",sep="/")
        png<-paste(opt$outdir,"venn.down.png",sep="/")
    }

    pdf(pdf)
    p <- venn.diagram(x = get(i), 
                 category = names(get(i)), 
                 filename = NULL, 
                 reverse = TRUE, 
                 lty = "blank",
                 margin = 0.3, 
                 fill = f[[length(get(i))-1]], 
                 cat.cex = 1,
                 cex = 0.9,
                 sub.cex = 0.7,
                 alpha = 0.6,
    )
    grid.draw(p)
    dev.off()
    png(png)
    p <- venn.diagram(x = get(i),
                 category = names(get(i)),
                 filename = NULL,
                 reverse = TRUE,
                 lty = "blank",
                 margin = 0.3,
                 fill = f[[length(get(i))-1]],
                 cat.cex = 1,
                 cex = 0.9,
                 sub.cex = 0.7,
                 alpha = 0.6,
    )
    grid.draw(p)
    dev.off()
}