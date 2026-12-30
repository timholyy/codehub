library(ggplot2)
library(reshape2)
in_file <- "Unigene.rpkm.xls"
argv <- commandArgs(TRUE)
in_file <- argv[1]
out_dir <- argv[2]
df <- read.table(in_file, sep = "\t", header = T, stringsAsFactors = F, 
                 check.names = F, quote = "", row.names = 1)
if(ncol(df) < 2){
	df[,2] <- colnames(df)[1]
	me <- df[df[,1] > 0,]
	me[,1] <- log10(me[,1])
	colnames(me) <- c("value","sample")
}else{
df <- df[apply(df, 1, any), ]
df <- log10(df)
me <- melt(df)
colnames(me)[1] <- "sample"

}
q <- ggplot(data = me, aes(x = value, color = sample, fill = sample)) +
    geom_density(alpha = .2, size = 0.25) +
    labs(x = "log10(FPKM)")
ggsave(paste(out_dir,"FpkmDensityDistribution.png",sep="/"), width = 6.5, height = 5)
ggsave(paste(out_dir,"FpkmDensityDistribution.pdf",sep="/"), width = 6.5, height = 5)
