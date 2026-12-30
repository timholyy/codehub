library("optparse")

option_list <- list(
        make_option(c("-i", "--infile"), help="rpkm"),
        make_option(c("-o", "--outdir"), help="output directory, default %default", default="."),
        #make_option(c("--height"), help="the height of picture, default 0.9 * sample_number",type="double"),
        #make_option(c("--width"), help="the width of picture, default 1.2 * sample_number",type="double"),
        make_option(c("--x_title_text"), help="title on x-axis, default %default", default="log10( FPKM )"),
        make_option(c("--x_title_fontsize"), help="font size of title on x-axis, default %default", default=15,type="double"),
	make_option(c("--y_title_fontsize"), help="font size of title on y-axis, default %default", default=15,type="double"),
        make_option(c("--x_break_fontsize"), help="font size of break on x-axis, default %default",default=12,type="double"),
        make_option(c("--y_break_fontsize"), help="font size of break on y-axis, default %default",default=12,type="double")
)
opt <- parse_args(OptionParser(option_list=option_list))

##################################################
library(ggplot2)
library(reshape2)

df <- read.table(opt$infile, sep = "\t", header = T, stringsAsFactors = F,
                 check.names = F, quote = "", row.names = 1)
df <- df[apply(df, 1, any), ]
df <- log10(df)
me <- melt(df)
colnames(me)[1] <- "sample"

#if(is.null(opt$width)){
#        opt$width=(ncol(df)-1)*1.2
#}
#if(is.null(opt$height)){
#        opt$height=(ncol(df)-1)*0.9
#}

q <- ggplot(data = me, aes(x = value, color = sample, fill = sample)) +
	geom_density(alpha = .2, size = 0.25) +
	labs(x = opt$x_title_text)+
	theme(axis.title.x = element_text(size = opt$x_title_fontsize),
	axis.title.y = element_text(size = opt$y_title_fontsize),
	axis.text.x = element_text(size = opt$x_break_fontsize),
	axis.text.y = element_text(size = opt$y_break_fontsize))

ggsave(paste(opt$outdir,"density.png",sep="/"))#,width = opt$width, height = opt$height) #w 6.5, h 5
ggsave(paste(opt$outdir,"density.pdf",sep="/"))#, width = opt$width, height = opt$height)
