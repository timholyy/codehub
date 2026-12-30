#!/usr/bin/Rscript
library("optparse")

option_list <- list(
        make_option(c("-i", "--infile"), help="input file, fpkm matrix"),
        make_option(c("-l", "--list"), help="input file,venn.list"),
        make_option(c("-o", "--outdir"), help="output directory, default %default", default=".")
)
opt <- parse_args(OptionParser(option_list=option_list))

##################################################

library(VennDiagram)

vs_file=read.table(opt$list,head=F)
for(i in rownames(vs_file)){
	pair=strsplit(as.character(vs_file[i,]),split=",")
	pair=data.frame(pair)
	pair1=as.character(pair[1,])
	pair2=as.character(pair[2,])

	DEGs=list()
	file=read.table(opt$infile,sep="\t",head=T,row.names=1)
	for(j in rownames(pair)){
		pairname=as.character(pair[j,])
		DEG=subset(file,file[,pair[j,]]==1)
		DEG_list=rownames(DEG)
		DEGs[[pairname]]=DEG_list
#		print(class(pairname))
#		q()
	}
#print(length(DEGs))
#q()
	names(DEGs)

	f2 <- c("deepskyblue3", "firebrick3")
	f3 <- c("firebrick3", "limegreen", "deepskyblue3")
	f4 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1")
	f5 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple")
	f6=c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple","green")
	f <- list(f2, f3, f4, f5, f6)

	pdf(paste(opt$outdir,paste(pair1,"_",pair2,"venn.pdf",sep=""),sep="/"))
	p <- venn.diagram(x = DEGs, 
	             category = names(DEGs), 
	             filename = NULL, 
	             reverse = TRUE, 
	             lty = "blank",
	             margin = 0.3, 
	             fill = f[[length(DEGs)-1]], 
	             cat.cex = 1,
	             cex = 0.9,
	             sub.cex = 0.7,
	             alpha = 0.6,
	)
	grid.draw(p)
	dev.off()
	png(paste(opt$outdir,paste(pair1,"_",pair2,".venn.png",sep=""),sep="/"))
	p <- venn.diagram(x = DEGs,
	             category = names(DEGs),
	             filename = NULL,
	             reverse = TRUE,
	             lty = "blank",
	             margin = 0.3,
	             fill = f[[length(DEGs)-1]],
	             cat.cex = 1,
	             cex = 0.9,
	             sub.cex = 0.7,
	             alpha = 0.6,
	)
	grid.draw(p)
	dev.off()
}
