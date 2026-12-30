library("optparse")

option_list <- list(
        make_option(c("-i", "--infile"), help="peaks.bed"),
        make_option(c("-r", "--gtf"), help="reference.gtf"),
        make_option(c("-f", "--use_gff"), help="if use this option, -r/--gtf should be gff format",action="store_true"),
        make_option(c("-o", "--outdir"), help="output dir"),
        make_option(c("-t", "--type"), help="promoter or exon or intron, default %default",default="promoter"),
        make_option(c("--tssRegion_up"), help="specify the upstream limit of tss Region, default %default",default=3000,type="double"),
        make_option(c("--tssRegion_down"), help="specify the downstream limit of tss Region, default %default",default=3000,type="double"),
        make_option(c("--exonRegion_up"), help="specify the upstream limit of exon Region, default %default",default=1000,type="double"),
        make_option(c("--exonRegion_down"), help="specify the downstream limit of exon Region, default %default",default=1000,type="double"),
        make_option(c("--intronRegion_up"), help="specify the upstream limit of intron Region, default %default",default=1000,type="double"),
        make_option(c("--intronRegion_down"), help="specify the downstream limit of intron Region, default %default",default=1000,type="double")
)
opt <- parse_args(OptionParser(option_list=option_list))

##################################################
library("ChIPseeker")
library("GenomicFeatures")
library(ggplot2)

peaks=list()
files=read.table(opt$infile,sep="\t",head=F)
for(i in rownames(files)){
        sample=as.character(files[i,1])
	bedfile=as.character(files[i,2])
        peaks[[sample]]=readPeakFile(bedfile)
}

if(is.null(opt$use_gff)){
        txdb <- makeTxDbFromGFF(opt$gtf,format="gtf")
}else{
        txdb <- makeTxDbFromGFF(opt$gtf)
}

xlim=c(-opt$tssRegion_up,opt$tssRegion_down)
if(opt$type=="promoter"){
	window <- getPromoters(TxDb=txdb, upstream=opt$tssRegion_up, downstream=opt$tssRegion_down)
}else if(opt$type=="exon"){
	window <- getBioRegion(TxDb=txdb, upstream=opt$exonRegion_up, downstream=opt$exonRegion_down,by = "exon")
	xlim=c(-opt$exonRegion_up,opt$exonRegion_down)
}else if(opt$type=="intron"){
        window <- getBioRegion(TxDb=txdb, upstream=opt$intronRegion_up, downstream=opt$intronRegion_down,by = "intron")
	xlim=c(-opt$intronRegion_up,opt$intronRegion_down)
}

tagMatrixList <- lapply(peaks, getTagMatrix, windows=window)
#pdf(paste(opt$outdir,"/",opt$type,"_avgprof.pdf",sep=""))

p=plotAvgProf(tagMatrixList, xlim=xlim, facet="row")+
  scale_x_continuous(breaks=c(xlim[1], floor(xlim[1]/2),0,floor(xlim[2]/2), xlim[2]),
  labels=c(xlim[1], floor(xlim[1]/2),0,floor(xlim[2]/2), xlim[2]))
#dev.off()

#png(paste(opt$outdir,"/",opt$type,"_avgprof.png",sep=""))
#plotAvgProf(tagMatrixList, xlim=c(-xlim, xlim), conf=0.95, facet="row")
#dev.off()
ggsave(plot = p,filename = paste(opt$outdir,"/",opt$type,"_avgprof.pdf",sep=""))
ggsave(plot = p,filename = paste(opt$outdir,"/",opt$type,"_avgprof.png",sep=""))
