library(VennDiagram)

argv <- commandArgs(TRUE)
outdir=argv[2]
peaks=list()
file=read.table(argv[1],sep="\t",head=T)

for (i in colnames(file)){
	peaks[[i]]=file[[i]]
}

f2 <- c("deepskyblue3", "firebrick3")
f3 <- c("firebrick3", "limegreen", "deepskyblue3")
f4 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1")
f5 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple")
f6=c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple","green")
f <- list(f2, f3, f4, f5, f6)

pdf(paste(outdir,"peaks_venn.pdf",sep="/"))
p <- venn.diagram(x = peaks,
             category = names(peaks),
             filename = NULL,
             reverse = TRUE,
             lty = "blank",
             margin = 0.3,
             fill = f[[length(peaks)-1]],
             cat.cex = 1,
             cex = 0.9,
             sub.cex = 0.7,
             alpha = 0.6,
)
grid.draw(p)
dev.off()
png(paste(outdir,"peaks_venn.png",sep="/"))
p <- venn.diagram(x = peaks,
             category = names(peaks),
             filename = NULL,
             reverse = TRUE,
             lty = "blank",
             margin = 0.3,
             fill = f[[length(peaks)-1]],
             cat.cex = 1,
             cex = 0.9,
             sub.cex = 0.7,
             alpha = 0.6,
)
grid.draw(p)
dev.off()
