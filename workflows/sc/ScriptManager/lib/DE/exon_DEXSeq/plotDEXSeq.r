library("optparse")

option_list <- list(
	make_option(c("-i", "--in"), help="DEXSeq result"),
	make_option(c("-g", "--gene"), help="gene to plot"),
	make_option(c("-o", "--outdir"), help="output directory, default %default", default=".")
)
opt <- parse_args(OptionParser(option_list=option_list))

if (is.null(opt$in) || is.null(opt$gene)){
	print_help(opt_parser)
 }

 ##################################################
suppressPackageStartupMessages( library( "DEXSeq" ) )

dxr = read.table(opt$in, sep="\t", header=TRUE)

pdf( paste(opt$outdir, "/", gene, ".pdf", sep="") )
plotDEXSeq( dxr, opt$gene, legend=TRUE, cex.axis=1.2, cex=1.3, lwd=2 )
dev.off()
png( paste(opt$outdir, "/", gene, ".png", sep="") )
plotDEXSeq( dxr, opt$gene, legend=TRUE, cex.axis=1.2, cex=1.3, lwd=2 )
dev.off()