library(ggplot2)
argv <- commandArgs(TRUE)
in_file <- argv[1]
out_dir <- argv[2]
df <- read.table(in_file, sep = "\t", 
                 stringsAsFactors = F, quote = "", header = T)
df = df[-6,]
 df$Database=factor(df$Database,levels=df$Database);

 q <- ggplot(df, aes(Database,Number)) +
	geom_bar(stat="identity",fill=I("#1E90FF"),width=0.5) +
	ylab("Unigene")
ggsave(paste(out_dir,"Annotation.distribution.pdf",sep='/'), width = 5, height = 5)
ggsave(paste(out_dir,"Annotation.distribution.png",sep='/'), width = 5, height = 5)




