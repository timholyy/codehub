#!/usr/bin/Rscript
#argv=c("-cytoBand","Oar.txt","-position","flag.mRNA.position.txt,flag.lncRNA.position.txt,flag.circRNA.position.txt,","-out","out.pdf")
#argv=c("-cytoBand","/YZGROUP/personalbio/transcriptome/work/jinkd/Chenqm/workspace/T201801047/TPL20180275/01.gene/release-91-rattus_norvegicus/dna/1/cytoBand.txt","-position","DC1_vs_DC2.position,DC1_vs_DC3.position,DC_vs_HPC.position","-out","out.pdf")

argv=commandArgs(TRUE)
if(length(argv)==0){
  cat("\n USAGE:\n")
  cat("   PROGRAM_genome_circlize.R -cytoBand <> -position <> -out <>\n")
  cat("     -cytoBand  Oar.txt or cytoBand_chroose.txt \n")
  cat("     -position  flag.circRNA.position.txt, split by comma if > 2 file \n")
  cat("     -out  out.pdf \n\n")
  
  quit()
  n
  
}

for(i in (seq(1,length(argv),2))){
  if(argv[i]=="-cytoBand"){
    cytoBand=argv[i+1]
  }
  if(argv[i]=="-position"){
    position=argv[i+1]
  }
  if(argv[i]=="-out"){
    out=argv[i+1]
  }
}

library(circlize) 


col = c(psnColorVec)
#c(psnColorSet$Set4, psnColorSet$Set3)

pdf(out)
circos.clear()

#文本方向“inside”, “outside”, “reverse.clockwise”, “clockwise”, “downward”, “bending”, “bending.inside”, “bending.outside”
circos.initializeWithIdeogram(cytoBand,plotType = NULL) 
#add chromosome name
circos.trackPlotRegion(ylim = c(0, 1), bg.border = NA, track.height = 0.05,
                       panel.fun = function(x, y) { 
                         xlim = get.cell.meta.data("xlim") 
                         chr = get.cell.meta.data("sector.index") 
                         circos.text(mean(xlim), 0.5, labels = chr, cex=0.5, facing = "inside", niceFacing = TRUE) })

#add chromosome color
circos.trackPlotRegion(ylim = c(0, 1), bg.border = col, bg.col = col, 
                       panel.fun = function(x, y) { 
                         chr = get.cell.meta.data("sector.index") 
                         circos.axis(h = "bottom", labels = NULL, sector.index = chr, 
                                     direction = "inside", major.tick.percentage = 0.2) }, track.height = 0.05) 

positions=unlist(strsplit(position,","))
track.height=0.6/length(positions)
if(track.height>0.1){
	track.height=0.1
}
for(DESeq_file in positions){
	#建立柱状图的轨道
	DESeq=read.table(DESeq_file,sep="\t",head=T)
	Ninf=subset(DESeq,!grepl("Inf",log2FC))
	max=max(Ninf[,"log2FC"])
	min=min(Ninf[,"log2FC"])
	Ainf=subset(DESeq,log2FC>max)
	Binf=subset(DESeq,log2FC<min)
	DESeq[rownames(Ainf),"log2FC"]=max
	DESeq[rownames(Binf),"log2FC"]=min
	DESeq2=DESeq[DESeq$color!="grey",]
	DESeq1=DESeq[DESeq$color=="grey",]

	if(length(positions)==1){
		circos.trackPlotRegion(factors = DESeq$Chromosome,track.height = 0.15,bg.border = "white",
			       ylim=c(min(as.numeric( DESeq$log2FC)),max(as.numeric( DESeq$log2FC))))

	}
	circos.trackPlotRegion(factors = DESeq$Chromosome,track.height = track.height,bg.border = "white",ylim=c(min(as.numeric( DESeq$log2FC)),max(as.numeric( DESeq$log2FC))))

	circos.trackPoints(DESeq1$Chromosome, x = (DESeq1$Star+DESeq1$End)/2, y = DESeq1$log2FC, pch = 16,cex=0.2, col = as.character(DESeq1$color))
	#circos.trackLines(DESeq1$Chromosome, x = (DESeq1$Star+DESeq1$End)/2, y = DESeq1$log2FC, cex=0.1, col=DESeq1$color,type="h",baseline=0)
	circos.trackPoints(DESeq2$Chromosome, x = (DESeq2$Star+DESeq2$End)/2, y = DESeq2$log2FC, pch = 16, cex=0.2, col = as.character(DESeq2$color))
	circos.trackLines(DESeq2$Chromosome, x = (DESeq2$Star+DESeq2$End)/2, y = DESeq2$log2FC, cex=0.15, col=as.character(DESeq2$color),type="h",baseline=0)
}
dev.off()



png(sub("pdf$","png",out))
circos.clear()

circos.initializeWithIdeogram(cytoBand,plotType = NULL) 
#add chromosome name
circos.trackPlotRegion(ylim = c(0, 1), bg.border = NA, track.height = 0.05,
                       panel.fun = function(x, y) { 
                         xlim = get.cell.meta.data("xlim") 
                         chr = get.cell.meta.data("sector.index") 
                         circos.text(mean(xlim), 0.5, labels = chr, cex=0.5, facing = "inside", niceFacing = TRUE) })

#add chromosome color
circos.trackPlotRegion(ylim = c(0, 1), bg.border = col, bg.col = col, 
                       panel.fun = function(x, y) { 
                         chr = get.cell.meta.data("sector.index") 
                         circos.axis(h = "bottom", labels = NULL, sector.index = chr, 
                                     direction = "inside", major.tick.percentage = 0.2) }, track.height = 0.05) 

positions=unlist(strsplit(position,","))
track.height=0.6/length(positions)
if(track.height>0.1){
	track.height=0.1
}
for(DESeq_file in positions){
	#建立柱状图的轨道
	DESeq=read.table(DESeq_file,sep="\t",head=T)
	Ninf=subset(DESeq,!grepl("Inf",log2FC))
	max=max(Ninf[,"log2FC"])
	min=min(Ninf[,"log2FC"])
	Ainf=subset(DESeq,log2FC>max)
	Binf=subset(DESeq,log2FC<min)
	DESeq[rownames(Ainf),"log2FC"]=max
	DESeq[rownames(Binf),"log2FC"]=min
	DESeq2=DESeq[DESeq$color!="grey",]
	DESeq1=DESeq[DESeq$color=="grey",]

	if(length(positions)==1){
		circos.trackPlotRegion(factors = DESeq$Chromosome,track.height = 0.15,bg.border = "white",
			       ylim=c(min(as.numeric( DESeq$log2FC)),max(as.numeric( DESeq$log2FC))))

	}
	circos.trackPlotRegion(factors = DESeq$Chromosome,track.height = track.height,bg.border = "white",ylim=c(min(as.numeric( DESeq$log2FC)),max(as.numeric( DESeq$log2FC))))

	circos.trackPoints(DESeq1$Chromosome, x = (DESeq1$Star+DESeq1$End)/2, y = DESeq1$log2FC, pch = 16,cex=0.2, col = as.character(DESeq1$color))
	#circos.trackLines(DESeq1$Chromosome, x = (DESeq1$Star+DESeq1$End)/2, y = DESeq1$log2FC, cex=0.1, col=DESeq1$color,type="h",baseline=0)
	circos.trackPoints(DESeq2$Chromosome, x = (DESeq2$Star+DESeq2$End)/2, y = DESeq2$log2FC, pch = 16, cex=0.2, col = as.character(DESeq2$color))
	circos.trackLines(DESeq2$Chromosome, x = (DESeq2$Star+DESeq2$End)/2, y = DESeq2$log2FC, cex=0.15, col=as.character(DESeq2$color),type="h",baseline=0)
}
dev.off()

