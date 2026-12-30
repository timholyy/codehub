arguments=commandArgs(TRUE)

in_file <- arguments[1]
prefix <- arguments[2]

library(circacompare)
library(ggplot2)
df <- read.table(in_file,sep = "\t",header = T,quote = "")
out <- circacompare(x = df, col_time = "time", col_group = "group",col_outcome = "value",alpha_threshold = 1,period = 24)
out[[1]]+xlim(c(0, 20))
ggsave(paste(prefix,".png",sep=""))
ggsave(paste(prefix,".pdf",sep=""))
write.table(t(out[[2]]),paste(prefix,".summary.txt",sep=""),sep="\t",quote = F,row.names = F,col.names = F)
