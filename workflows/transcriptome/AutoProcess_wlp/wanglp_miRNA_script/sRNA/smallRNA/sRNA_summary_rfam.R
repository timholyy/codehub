library(ggplot2)
library(hash)
argv <- commandArgs(TRUE)
in_file <- argv[2]
config_file <- argv[1]
outdir="."
if(length(argv)==3){
	outdir=argv[3]
}
df <- read.table(in_file, sep = "\t", header = T, stringsAsFactors = F)
config <- read.table(config_file, header = F, sep = "\t", 
                     stringsAsFactors = F, quote = "")
h <- hash(config[,4], config[,1])
df$sample <- vapply(df$seqID, function(x) h[[strsplit(x, split = '_')[[1]][1]]], character(1))
summ_unique <- tapply(df$count, list(df$sample, df$type), length)
summ_total <- tapply(df$count, list(df$sample, df$type), sum)
summ_unique <- cbind(sample = rownames(summ_unique), summ_unique)
summ_total <- cbind(sample = rownames(summ_total), summ_total)
write.table(summ_unique, paste(outdir,"/Rfam_unique.summary",sep=""), sep = "\t", quote = F, row.names = F)
write.table(summ_total, paste(outdir,"/Rfam_total.summary",sep=""), sep = "\t", quote = F, row.names = F)

