library(ggplot2)
argv <- commandArgs(TRUE)
in_file <- argv[1]
out_dir <- argv[2]
df <- read.table(in_file, sep = "\t", 
                 stringsAsFactors = F, quote = "", header = T)
df$Length=factor(df$Length,levels=df$Length);
if("Contig" %in% colnames(df)){
 q <- ggplot(df, aes(Length,Contig)) +
	geom_bar(stat="identity",fill=I("#1E90FF")) +
	theme(axis.text.x=element_text(angle=90))
ggsave(paste(out_dir,"Contig.distribution.pdf",sep='/'), width = 10, height = 5.8)
}

 q <- ggplot(df, aes(Length,Transcript)) +
	geom_bar(stat="identity",fill=I("#1E90FF")) +
	theme(axis.text.x=element_text(angle=90))
ggsave(paste(out_dir,"Transcript.distribution.pdf",sep='/'), width = 10, height = 5.8)
ggsave(paste(out_dir,"Transcript.distribution.png",sep='/'), width = 10, height = 5.8)
 q <- ggplot(df, aes(Length,Unigene)) +
	geom_bar(stat="identity",fill=I("#1E90FF")) +
	theme(axis.text.x=element_text(angle=90))
ggsave(paste(out_dir,"Unigene.distribution.pdf",sep='/'), width = 10, height = 5.8)
ggsave(paste(out_dir,"Unigene.distribution.png",sep='/'), width = 10, height = 5.8)



