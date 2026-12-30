library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_file1 <- commandArgs(TRUE)[2]
df <- read.table(in_file, sep = "\t", header = T, 
                 stringsAsFactors = F, check.names = F)
#df=df[,c(2,3,7,8)]

#colnames(df) <- c("GO","GOSlim", "Description", "Number")
df$GOSlim <- factor(df$Catergory, levels = unique(df$Catergory))
df$Description <- factor(df$Description, levels = rev(df$Description))

q <- ggplot(data = df,aes(Description,Number,fill=Catergory)) +
 geom_col()+
 theme(legend.title = element_blank(),panel.grid.major = element_line(size = 0.1), panel.grid.minor = element_line(size = 0.05),axis.ticks = element_line(size = 0.1),axis.text.x=element_text(size=8,angle=90,vjust=0.5,hjust=1)) +
 xlab("GO Term")# + ylab("Number")
ggsave("GO_barplot.pdf", width = 10, height = 10)

