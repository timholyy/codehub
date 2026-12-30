library("optparse")

option_list <- list(
	make_option(c("-i", "--infile"), help="peaks.bed"),
	make_option(c("-r", "--gtf"), help="reference.gtf"),
	make_option(c("-f", "--use_gff"), help="if use this option, -r/--gtf should be gff format",action="store_true"),
	make_option(c("-o", "--outfile"), help="output file"),
	make_option(c("--rip"), help="if use this option, nearest gene and transcript will not be output",action="store_true"),
	make_option(c("--tssRegion_up"), help="specify the upstream limit of tss Region, default %default",default=-3000,type="double"),
	make_option(c("--tssRegion_down"), help="specify the downstream limit of tss Region, default %default",default=3000,type="double")
)
opt <- parse_args(OptionParser(option_list=option_list))

##################################################
library("ChIPseeker")
library("GenomicFeatures")

if(is.null(opt$use_gff)){
	txdb <- makeTxDbFromGFF(opt$gtf,format="gtf")
}else{
	txdb <- makeTxDbFromGFF(opt$gtf)
}

if(is.null(opt$rip)){
        genomicAnnotationPriority = c("Promoter", "5UTR", "3UTR", "Exon", "Intron","Downstream", "Intergenic")
}else{
        genomicAnnotationPriority = c("Exon", "Intron", "5UTR", "3UTR", "Promoter","Downstream", "Intergenic")
}

peakAnno <- annotatePeak(opt$infile, tssRegion=c(opt$tssRegion_up, opt$tssRegion_down), TxDb=txdb, genomicAnnotationPriority=genomicAnnotationPriority)
df=as.data.frame(peakAnno)
if(is.null(opt$rip)){
	df=data.frame(ID=df$V4,Chr=df$seqnames,Start=df$start,End=df$end,Locus=df$annotation,Nearest_Gene=df$geneId,Nearest_Trans=df$transcriptId,Distance_To_TSS=df$distanceToTSS)
}else{
	df=data.frame(ID=df$V4,Chr=df$seqnames,Start=df$start,End=df$end,Locus=df$annotation)
}
write.table(df,opt$outfile,row.names = FALSE,quote = FALSE,sep="\t")

