library(ggplot2)
library(reshape2)
library(hash)
argv <- commandArgs(TRUE)
expression_file <- argv[1]
reads_count_file <- argv[2]
out_dir="."
if(length(argv)==3){
	out_dir=argv[3]
}
pdf=paste(out_dir,"/CPM.pdf",sep="")
png=paste(out_dir,"/CPM.png",sep="")

txt=paste(out_dir,"/CPM.txt",sep="")


name <- (read.table(expression_file, sep = '\t', header = F, stringsAsFactors = F,
                check.names = F,row.names=1, quote = ''))[1,]
df <- read.table(expression_file, sep = "\t", header = T, stringsAsFactors = F, 
                 check.names = F, quote = "", row.names = 1)
colnames(df)=t(name)



counts <- read.table(reads_count_file, sep = '\t', header = T, stringsAsFactors = F,
		check.names = F, quote = '')

h <- hash(counts[,1], counts[,4])
df <- df[apply(df, 1, any), ]
lib_size <- vapply(colnames(df), function(x) 1000000 / h[[x]], numeric(1))
df <- sweep(df, 2, lib_size, FUN = "*")
dff <- cbind(rownames(df), df)
colnames(dff)[1] <- "ID"
write.table(dff, txt, sep = "\t", quote = F, row.names = F)
df <- log10(df)
me <- melt(df)
colnames(me)[1] <- "sample"
q <- ggplot(data = me, aes(x = value, color = sample, fill = sample)) +
    geom_density(alpha = .2, size = 0.25) +
    labs(x = "log10(CPM)")
ggsave(pdf, width = 6.5, height = 5)
ggsave(png, width = 6.5, height = 5)

