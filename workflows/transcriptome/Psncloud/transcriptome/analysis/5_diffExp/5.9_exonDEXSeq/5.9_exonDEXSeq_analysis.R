#!/usr/bin/env Rscript

suppressPackageStartupMessages( library( "DEXSeq" ) )
library("zip")
library(tidyverse)


check_group=function(map) {
  #map.tsv
  group <- read.table(map, sep="\t", header=TRUE)
  group_freq <- as.data.frame(table(group[,3]))
  group_with_rep <- as.character(group_freq[group_freq$Freq >1,][,1])
  #group_no_rep <- as.character(group_freq[group_freq$Freq <2,][,1])
  if (length(group_with_rep)==0){
    stop("Can't do this analysis without replicates")
  }else{
    if (length(group_with_rep)==length(unique(group[,3]))) {
      return (group)
    }else{
      nrows <- c()
      for(i in 1:nrow(group)){
        if (group[i,3] %in% group_with_rep) {
          nrows <- c(nrows, i)
        }
      }
      group <- group[nrows,]
      return (group)
    }
  }
}


filter_contrast=function(map,contrast) {
  group <- check_group(map)
  contrast <- read.table(contrast, header = FALSE)
  colnames(contrast) <- "Control_vs_Case"
  contrast <- contrast %>% separate(Control_vs_Case, c("Control", "Case"), sep = "_vs_")
  nrows <- c()
  for(i in 1:nrow(contrast)){
    if ((contrast[i,1] %in% group[,3]) && (contrast[i,2] %in% group[,3])) {
      nrows <- c(nrows, i)
    }
  }
  contrast <- contrast[nrows,]
  return(contrast)
}


runDEXSeq=function(map,contrast,indir,gff,padj,outdir) {
  #map.tsv
  #group <- read.table(map, sep="\t", header=TRUE)
  group <- check_group(map)
  group <- data.frame(row.names=group[,1], group=group[,3]) 
  
  #compare.tsv
  #contrast <- read.table(contrast, header = FALSE, colClasses="character")
  contrast <- filter_contrast(map,contrast)
  
  for(i in rownames(contrast)){
    ctrl = contrast[i,1]
    case = contrast[i,2]
    
    # get all samples involved in this contrast
    samples = c( rownames(subset(group, group == ctrl)),
                 rownames(subset(group, group==case)) )
    
    # get these samples's read count file
    countFiles=paste(indir, "/", samples, ".counts", sep="")
    
    # get group info of these samples's
    sampleData = data.frame(row.names=samples, condition=as.character(group[samples,]))
    
    # use DEXSeqDataSetFromHTSeq to transform read count from HTSeq to the format DEXSeq accept
    dxd <- DEXSeqDataSetFromHTSeq(
      countFiles,
      sampleData = sampleData,
      design = ~ sample + exon + condition:exon,
      flattenedfile = gff
    )
    
    dxr = DEXSeq(dxd)
    dxr <- as.data.frame(dxr)
    dxr = dxr[dxr$featureID!="" & dxr$exonBaseMean > 0,]
    
    for (n in 3:10) {
      dxr[,n] = round(dxr[,n],digits=4)
    }
    
    # sort by padjust
    dxr <- dxr[order(dxr$padj),]
    
    # change the col name
    colnames(dxr) <- sub("groupID", "GeneID", colnames(dxr))
    
    # transcript
    dxr$transcripts <- sub("c\\(", "", dxr$transcripts)
    dxr$transcripts <- sub("\\)", "", dxr$transcripts)
    dxr$transcripts <- gsub("\"", "", dxr$transcripts)
    dxr$transcripts <- gsub(", ", "+", dxr$transcripts)
    
    # create a directory to store all results
    subdir = paste(outdir, "/all.exonDEXSeq/", ctrl,"_vs_",case, "_plot", sep="")
    if(!file.exists(subdir)){
      dir.create(subdir,recursive = TRUE)
    }
    
    write.table(dxr, paste(outdir, "/all.exonDEXSeq/", ctrl,"_vs_",case, ".DEXSeqResults.txt", sep=""), quote=F, sep="\t", row.names=F)
    # obtain genes with padj < specified value, and remove duplications
    padjust = padj
    specified_lines = subset( dxr, dxr$padj < padjust)
    write.table(specified_lines, paste(outdir, "/all.exonDEXSeq/", ctrl,"_vs_",case, ".DEXSeq.padj_0.05.txt", sep=""), quote=F, sep="\t", row.names=F)
    genes = unique( specified_lines$groupID )[1:100]
    
    # plot 
    for(gene in genes){
      pdf( paste(subdir, "/", gene, ".pdf", sep="") )
      plotDEXSeq( dxr, gene, legend=TRUE, cex.axis=1.2, cex=1.3, lwd=2 )
      dev.off()
    }
  }
  # compress files
  setwd(outdir)
  zip("all.exonDEXSeq.zip", paste0("all.exonDEXSeq/",list.files("all.exonDEXSeq/")))
  # Delete the original files
  unlink(paste(outdir, "/all.exonDEXSeq",sep=""), recursive=TRUE)    
}


main=function(conf){
  if(conf != ""){
    source(conf)
  }
  runDEXSeq(map,contrast,indir,gff,padj,outdir)
}

argv <- commandArgs(TRUE)
main(argv[1])











