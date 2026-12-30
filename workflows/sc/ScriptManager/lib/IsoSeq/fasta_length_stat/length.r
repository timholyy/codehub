library(ggplot2)
argv <- commandArgs(TRUE)
in_file <- argv[1]
out_dir <- argv[2]
df <- read.table(in_file, sep = "\t", 
                 stringsAsFactors = F, quote = "", header = T)
df$Length=factor(df$Length,levels=df$Length);
 q <- ggplot(df, aes(Length,Number)) +
	geom_bar(stat="identity",fill=I("#1E90FF")) +
	theme(axis.text.x=element_text(angle=90))
ggsave(paste(out_dir,"length_distribution.pdf",sep='/'), width = 10, height = 5.8)
ggsave(paste(out_dir,"length_distribution.png",sep='/'), width = 10, height = 5.8)

