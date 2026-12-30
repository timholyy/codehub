#!/usr/bin/Rscript
library("optparse")

option_list <- list(
        make_option(c("-i", "--infile"), help="input file, 2 columns, each for sample name and DESeq result"),
        make_option(c("-o", "--outdir"), help="output directory, default %default", default=".")
)
opt <- parse_args(OptionParser(option_list=option_list))

##################################################

library(VennDiagram)

ncTrans = list()
df = read.table(opt$infile,sep="\t", head=T)
for(i in colnames(df)[-1]){
	ncTrans[[i]] = df[df[i]=="N", 1]
}
names(ncTrans)

f2 <- c("deepskyblue3", "firebrick3")
f3 <- c("firebrick3", "limegreen", "deepskyblue3")
f4 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1")
f5 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple")
f6=c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple","green")
f <- list(f2, f3, f4, f5, f6)

pdf(paste(opt$outdir,"venn.pdf",sep="/"))
p <- venn.diagram(x = ncTrans, 
             category = names(ncTrans), 
             filename = NULL, 
             reverse = TRUE, 
             lty = "blank",
             margin = 0.3, 
             fill = f[[length(ncTrans)-1]], 
             cat.cex = 1,
             cex = 0.9,
             sub.cex = 0.7,
             alpha = 0.6,
)
grid.draw(p)
dev.off()

png(paste(opt$outdir,"venn.png",sep="/"))
p <- venn.diagram(x = ncTrans,
             category = names(ncTrans),
             filename = NULL,
             reverse = TRUE,
             lty = "blank",
             margin = 0.3,
             fill = f[[length(ncTrans)-1]],
             cat.cex = 1,
             cex = 0.9,
             sub.cex = 0.7,
             alpha = 0.6,
)
grid.draw(p)
dev.off()

