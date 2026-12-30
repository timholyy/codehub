library("optparse")

option_list <- list(
        make_option(c("-i", "--infile"), help="Transcript type summary"),
        make_option(c("-p", "--prefix"), help="output file prefix, default %default", default="barplot"),
        #make_option(c("--height"), help="the height of picture, default %default", default=10, type="double"),
        #make_option(c("--width"), help="the width of picture, default %default", default=15, type="double"),
	make_option(c("--x_title"), help="title on x-axis, default %default", default="Scale"),
        #make_option(c("--x_title_fontsize"), help="font size of title on x-axis, default %default", default=14, type="double"),
        #make_option(c("--y_title_fontsize"), help="font size of title on y-axis, default %default", default=14, type="double"),
        #make_option(c("--x_break_fontsize"), help="font size of break on x-axis, default %default", default=14, type="double"),
        #make_option(c("--x_break_hjust"), help="horizontal position of break on x-axis, default %default", default=0, type="double"),
        make_option(c("--x_break_vjust"), help="vertical position of break on x-axis, default %default", default=0.5, type="double"),
        make_option(c("--x_break_angle"), help="angle of break on x-axis, default %default", default=0, type="double")
        #make_option(c("--y_break_fontsize"), help="font size of break on y-axis, default %default",default=14, type="double")
)
opt <- parse_args(OptionParser(option_list=option_list))

##################################################

library(ggplot2)
library(reshape2)
library(tidyr)

df1 = read.table(opt$infile, head=T)
df<- df1 %>% gather("Type","Number",mRNA:lncRNA)
#df = melt(df1,variable.name = "Type", value.name = "Number")
df$Scale = factor(df$Scale, levels=as.character(unique(df$Scale)))

q <- ggplot(df, aes(x=Scale, y=Number, fill=Type))+
  geom_bar( stat = "identity", width = 0.5, position = "dodge")+
  #geom_text(label=label,position=position_stack(.9), vjust=1.5,size=2.5)+
  xlab(opt$x_title)+
  theme_bw()+
  theme(panel.grid.major =element_blank(), panel.grid.minor = element_blank(),
        #axis.title.x = element_text(size = opt$x_title_fontsize),
        #axis.title.y = element_text(size = opt$y_title_fontsize),
        #axis.text.x = element_text(size = opt$x_break_fontsize, vjust = opt$x_break_vjust, hjust = opt$x_break_hjust, angle = opt$x_break_angle),
	axis.text.x = element_text( vjust = opt$x_break_vjust, angle = opt$x_break_angle),
        #axis.text.y = element_text(size = opt$y_break_fontsize)
  )

ggsave(paste(opt$prefix, "pdf",sep="."), width = 10, height = 6)
ggsave(paste(opt$prefix, "png",sep="."), width = 10, height = 6)
