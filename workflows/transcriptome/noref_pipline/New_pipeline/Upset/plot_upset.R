library("optparse")
library("UpSetR")

option_list <- list(
        make_option(c("-i", "--infile"), help="input file, matrix file, must only use two value ,1 mean exist, 0 mean not exist "),
        make_option(c("-o", "--outdir"), help="output directory, default %default", default="."),
	make_option(c("-n", "--nintersects"), help="Number of intersections to plot, default %default",default=40),
        make_option(c("-r", "--mbratio"), help="percet for barplot in the graph, default %default",default=0.6),
        make_option(c("-x", "--xlab"), help="title use in xlab, default %default",default="Number in each set"),
        make_option(c("-y", "--ylab"), help="title use in ylab, default %default",default="Number of each intersect")
)
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

if(is.null(opt$infile)){
  print_help(opt_parser);
  stop("must give -i/--infile", call.=FALSE)
 }
##################################################

df=read.table(opt$infile,header=T,sep="\t")
df2=read.table(opt$infile,header=F,sep="\t")
colnames(df)=as.matrix(df2[1,])

pdf(paste(opt$outdir,"UpSet.pdf",sep="/"),onefile=F,width=30, height=15)

upset(df,nsets=ncol(df)-1, number.angles = 0,nintersects=opt$nintersects , order.by = "freq",text.scale = c(2, 2,2, 2, 2,2),sets.x.label=opt$xlab,mainbar.y.label =opt$ylab )

dev.off()

png(paste(opt$outdir,"UpSet.png",sep="/"),width=2000, height=1000)

upset(df,nsets=ncol(df)-1, number.angles = 0,nintersects=opt$nintersects , order.by = "freq",mb.ratio = c(opt$mbratio, 1-opt$mbratio),text.scale = c(2, 2,2, 2, 2,2),sets.x.label=opt$xlab,mainbar.y.label =opt$ylab )

dev.off()
