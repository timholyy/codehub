library("optparse")

option_list <- list(
	make_option(c("-i", "--indir"), help="input directory, containing read count of each sample calculated by dexseq_count.py"),
	make_option(c("-s", "--groupFile"), help="sample group file, containing 2 columns, 'groupName\tsampleName'"),
	make_option(c("-c", "--contrastFile"), help="contrast file, containing 2 columns, 'controlGroup\tcaseGroup'"),
	make_option(c("-r", "--gff"), help="gff, containing 2 columns, 'groupName\tsampleName'"),
	make_option(c("-p", "--padj"), help="padj to filter genes, default %default", default=0.05, ),
	make_option(c("-o", "--outdir"), help="output directory, default %default", default=".")
)
opt <- parse_args(OptionParser(option_list=option_list))

if (is.null(opt$indir) || is.null(opt$groupFile) || is.null(opt$gff)){
	print_help(opt_parser)
 }

##################################################
suppressPackageStartupMessages( library( "DEXSeq" ) )

group = read.table(opt$groupFile)
group = data.frame(row.names=group[,2], group=group[,1]) 

# if contrastFile is not given, create contrast by group
if(is.null(opt$contrastFile)){
	contrast <- t(combn(unique(group$group), 2)) # use combn to get all combinations of each 2 groups
}else{
	contrast = read.table(opt$contrastFile, colClasses=c("character","character"))
}


for(i in rownames(contrast)){
	ctrl = as.character(contrast[i,1])
	case = as.character(contrast[i,2])

	# get all samples involved in this contrast
	samples = c( rownames(subset(group, group == ctrl)),
		rownames(subset(group, group==case)) )

	# get these samples's read count file
	countFiles=paste(opt$indir, "/", samples, ".counts", sep="")

	# get group info of these samples's
	sampleData = data.frame(row.names=samples, condition=as.character(group[samples,]))

	# use DEXSeqDataSetFromHTSeq to transform read count from HTSeq to the format DEXSeq accept
	dxd <- DEXSeqDataSetFromHTSeq(
		countFiles,
		sampleData = sampleData,
		design = ~ sample + exon + condition:exon,
		flattenedfile = opt$gff
	)
	dxr = DEXSeq(dxd)
	
	dxr2 <- as.data.frame(dxr)
	dxr2 = dxr2[dxr2$featureID!="" & dxr2$exonBaseMean > 0,]
	
	for (n in 3:10) {
	  dxr2[,n] = round(dxr2[,n],digits=4)
	}
	
	# sort by padjust
	dxr2 <- dxr2[order(dxr2$padj),]
	
	# change the col name
	colnames(dxr2) <- sub("groupID", "GeneID", colnames(dxr2))
	
	# transcript
	dxr2$transcripts <- sub("c\\(", "", dxr2$transcripts)
	dxr2$transcripts <- sub("\\)", "", dxr2$transcripts)
	dxr2$transcripts <- gsub("\"", "", dxr2$transcripts)
	dxr2$transcripts <- gsub(", ", "+", dxr2$transcripts)
	
	write.table(dxr2, paste(opt$outdir, "/", ctrl,"_vs_",case, ".DEXSeqResults.txt", sep=""), quote=F, sep="\t", row.names=F)
	#dxr2 = read.table(paste(opt$outdir, "/", ctrl,"_vs_",case, ".DEXSeqResults.txt", sep=""), sep="\t", header=TRUE)


	# plot MA 
  #      pdf(paste(opt$outdir, "/", ctrl, "_vs_", case, ".MA.pdf", sep=""))
  #      plotMA(dxr2, cex=0.8)
  #      dev.off()
	#png(paste(opt$outdir, "/", ctrl, "_vs_", case, ".MA.png", sep=""))
  #      plotMA(dxr2, cex=0.8)
  #      dev.off()


	# obtain genes with padj < specified value, and remove duplications
	#genes = unique( subset( dxr2, dxr2$padj < opt$padj)$groupID )
	#geneFile <- file( paste(opt$outdir, "/", ctrl,"_vs_",case,".DEXSeq.padj_0.05.txt", sep=""), "w" )
	#writeLines( as.character(genes), geneFile )
	#close( geneFile )
	specified_lines = subset( dxr2, dxr2$padj < opt$padj)
	write.table(specified_lines, paste(opt$outdir, "/", ctrl,"_vs_",case, ".DEXSeq.padj_0.05.txt", sep=""), quote=F, sep="\t", row.names=F)
	
	#genes = unique( specified_lines$groupID )
	genes = unique( specified_lines$GeneID )
	if(length(genes)>100){
		genes = genes[1:100]
	}
	# create a directory to store plot
	subdir = paste( opt$outdir, "/", "plot", sep="")
	if(!file.exists(subdir)){
		dir.create(subdir)
	}

	# plot 
	for(gene in genes){
		pdf( paste(subdir, "/", gene, ".pdf", sep="") )
		plotDEXSeq( dxr, gene, legend=TRUE, cex.axis=1.2, cex=1.3, lwd=2 )
		dev.off()
		#png( paste(subdir, "/", gene, ".png", sep="") )
		#plotDEXSeq( dxr2, gene, legend=TRUE, cex.axis=1.2, cex=1.3, lwd=2 )
		#dev.off()
	}
}
