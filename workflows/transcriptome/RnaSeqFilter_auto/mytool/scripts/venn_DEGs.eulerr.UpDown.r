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
library("Vennerable")
library("eulerr")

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

    data.list<-c()
    name.list<-c()
    data.plot<-Venn(get(i))

	for(area_name in names(data.plot@IntersectionSets)){
		split_name=unlist(strsplit(area_name,split=""))
		intersect_name<-c()
		for(j in 1:length(split_name)){
			if(split_name[j]=="1"){
				intersect_name=c(intersect_name,name[j])
			}
		}
		if(is.null(intersect_name)){
			next
		}
		intersect_name_paste<-paste(intersect_name,collapse="&")
		data.list=c(data.list,intersect_name_paste=length(data.plot@IntersectionSets[[area_name]]))
		name.list=c(name.list,intersect_name_paste)
	}
	names(data.list)=name.list
	print(data.list)
	pdf(pdf,width=10,height=10)
	data.eulerr.plot<-euler(data.list)
	col<-c("#ED90A4","#7EBA68","#6FB1E7")
	p<-plot(data.eulerr.plot,fills=list(fill=col,alpha=0.8),labels=list(col="black",font=8,fontsize=12),edges=F,quantities=T)
	grid.draw(p)
	dev.off()

	png(png,width=600,height=600)
	data.eulerr.plot<-euler(data.list)
	p<-plot(data.eulerr.plot,fills=list(fill=col,alpha=0.8),labels=list(col="black",font=8,fontsize=12),edges=F,quantities=T)
	grid.draw(p)
	dev.off()
}

