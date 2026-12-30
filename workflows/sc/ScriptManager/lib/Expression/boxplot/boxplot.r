library("optparse")

option_list <- list(
        make_option(c("-i", "--infile"), help="sample expression table, rpkm or fpkm"),
	make_option(c("-o", "--outdir"), help="output directory, default %default", default="."),
	#make_option(c("--height"), help="the height of picture, default 0.9 * sample_number",type="double"),
        #make_option(c("--width"), help="the width of picture, default 1.2 * sample_number",type="double"),
	#make_option(c("--x_title_text"), help="title on x-axis, default %default", default=""),
	#make_option(c("--x_title_fontsize"), help="font size of title on x-axis, default %default", default=15,type="double"),
        make_option(c("--y_title_text"), help="title on y-axis, default %default", default="log10( FPKM )"),
	make_option(c("--y_title_fontsize"), help="font size of title on y-axis, default %default", default=15,type="double"),
	make_option(c("--x_break_fontsize"), help="font size of break on x-axis, default %default",default=12,type="double"),
	make_option(c("--x_break_hjust"), help="horizontal position of break on x-axis, default %default", default=0.5,type="double"),
	make_option(c("--x_break_vjust"), help="vertical position of break on x-axis, default %default", default=0.5,type="double"),
	make_option(c("--x_break_angle"), help="angle of break on x-axis, default %default", default=0,type="double"),
        make_option(c("--y_break_fontsize"), help="font size of break on y-axis, default %default",default=12,type="double")
        #make_option(c("--y_break_hjust"), help="horizontal position of break on y-axis, default %default", default=0,type="double"),
        #make_option(c("--y_break_vjust"), help="vertical position of break on y-axis, default %default", default=0,type="double"),
        #make_option(c("--y_break_angle"), help="the angle of break on y-axis, default %default", default=0,type="double")
)
opt <- parse_args(OptionParser(option_list=option_list))

##################################################
library(ggplot2)
library("reshape2")
xx=read.table(opt$infile,header=F,row.names=1,check.names=F,sep="\t")
colnames(xx)=as.character(t(xx[1,]))
xx=subset(xx,rownames(xx)!=rownames(xx)[1])
xx1=matrix(as.numeric(as.matrix(xx)),nrow=nrow(xx))
colnames(xx1)=colnames(xx)
rownames(xx1)=rownames(xx)

df=data.frame(xx1,check.names=F)
df$Ensembl.ID=rownames(df)

#if(is.null(opt$width)){
#        opt$width=(ncol(df)-1)*1.2
#}
#if(is.null(opt$height)){
#        opt$height=(ncol(df)-1)*0.9
#}

df1 <- melt(df,id.vars="Ensembl.ID",value.name="fpkm",variable.name="sample")
qplot(sample,log10(fpkm),data=df1,geom="boxplot",fill=sample,xlab="",ylab=opt$y_title_text)+
theme(legend.position="none",
	#axis.title.x = element_text(size = opt$x_title_fontsize),
	axis.title.y = element_text(size = opt$y_title_fontsize),
	axis.text.x = element_text(size = opt$x_break_fontsize, vjust = opt$x_break_vjust, hjust = opt$x_break_hjust, angle = opt$x_break_angle),
	axis.text.y = element_text(size = opt$y_break_fontsize))#, vjust = opt$y_break_vjust, hjust = opt$y_break_hjust, angle = opt$y_break_angle))

ggsave(paste(opt$outdir,"boxplot.pdf",sep="/"))#, width = opt$width, height =opt$height )
ggsave(paste(opt$outdir,"boxplot.png",sep="/"))#,width=opt$width, height =opt$height )

