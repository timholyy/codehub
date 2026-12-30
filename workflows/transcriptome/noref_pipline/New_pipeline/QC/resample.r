library(ggplot2)
library(reshape2)
in_file <- "1a.re"
argv <- commandArgs(TRUE)
in_file <- argv[1]
df <- read.table(in_file, sep = " ", header = F)
df$V10 <- 1
df <- t(df)
x <- c(1:10) * 10
df <- cbind(df, x)
colnames(df) <- c('>100','60~100','15~60','5~15',"1~5","x")
rownames(df) <- NULL
df <- as.data.frame(df)
me <- melt(df, id = "x")
qplot(data = me, x = x, y = value, color = variable, geom = c("line", "point"),xlab="Mapped reads %",ylab="Fraction of Genes within 15% of final value")
ggsave(paste(in_file,"pdf",sep="."))
ggsave(paste(in_file,"png",sep="."))

