library(ggplot2)
argv <- commandArgs(TRUE)
in_file <- argv[1]
out_file <- argv[2]
df <- read.table(in_file, sep = "\t", 
                 stringsAsFactors = F, quote = "", header = T)
df$Description=paste(df$Category,df$Description,sep=":") 
q <- ggplot(df, aes(Category,Number, fill = Description)) +
	geom_bar(stat="identity")+ 
	xlab("Category")+ylab("Number")+
	#theme(legend.text = element_text(size = 10), legend.key = element_rect(size = 3),legend.background = element_rect(size = 5)) 
	theme(legend.text = element_text(size = 4), legend.key = element_rect(size = 3))

ggsave(out_file, width = 10, height = 6.8)
