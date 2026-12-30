library(ggplot2)
library(reshape2)

infile <- commandArgs(TRUE)[1]
outdir <- commandArgs(TRUE)[2]

df1=read.table(infile,head=T)
df1 = df1[-6,]
df = melt(df1,variable.name = "Type", value.name = "Number")


q <- ggplot(df, aes(x=EventType, y=Number, fill=Type))+
  geom_bar( stat = "identity", width = 0.5, position = "dodge")+
  #geom_text(label=label,position=position_stack(.9), vjust=1.5,size=2.5)+
  theme_bw()+
  theme(panel.grid.major =element_blank(), panel.grid.minor = element_blank(),
        #axis.title.x = element_text(size = opt$x_title_fontsize),
        #axis.title.y = element_text(size = opt$y_title_fontsize),
        #axis.text.x = element_text(size = opt$x_break_fontsize, vjust = opt$x_break_vjust, hjust = opt$x_break_hjust, angle = opt$x_break_angle),
        #axis.text.y = element_text(size = opt$y_break_fontsize)
  )

ggsave(paste(outdir,"diffAsSummary.pdf",sep="/"), width = 15, height = 10)
ggsave(paste(outdir,"diffAsSummary.png",sep="/"), width = 15, height = 10)
