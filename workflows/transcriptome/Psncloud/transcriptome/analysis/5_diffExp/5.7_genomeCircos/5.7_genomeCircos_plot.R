#!/usr/bin/env Rscript

library(circlize)
library(ComplexHeatmap)
library(gridBase)

plot_circos=function(cytoBand,indir) {
  col = c("#e16663","#7292aa","#90cbd3","#eaa58e","#8378ea","#73a373","#e4aa56","#dde3e9","#dec6bf","#b2b5ba","#1eaa39","#c23531","#2f4554","#61a0a8","#d48265","#312798","#749f83","#ca8622","#c4ccd3","#bda29a","#6e7074","#19c7b9","#e18784","#8098aa","#a2cdd3","#eab7a6","#a39bf4","#91ca8c","#eedd78","#e0e5e9","#deccc7","#b4b6ba","#37a2da","#924240","#2a363f","#56797e","#9f7161","#800080","#5f7767","#987139","#969a9e","#8e7e7a","#545557","#c71969","#7e1310","#0f2637","#20646d","#8a3c21","#530053","#26673c","#83520b","#406689","#7b4232","#1f214f","#c30d23")
  
  cytoBand <- read.table(cytoBand, sep="\t", header=FALSE)
  # initialize 
  circos.initializeWithIdeogram(cytoBand,plotType = NULL)
 
  #add chromosome name
  circos.trackPlotRegion(ylim = c(0, 1), bg.border = NA, track.height = 0.05,
                         panel.fun = function(x, y) {
                           xlim = get.cell.meta.data("xlim") 
                           chr = get.cell.meta.data("sector.index") 
                           circos.text(mean(xlim), 0.5, 
                                       labels = chr, 
                                       facing = "inside", 
                                       niceFacing = TRUE,
                                       cex=0.5) 
                           }
                         )
  
  #add chromosome color
  circos.trackPlotRegion(ylim = c(0, 1), bg.border = col, bg.col = col, track.height = 0.05, 
                         panel.fun = function(x, y) { 
                           chr = get.cell.meta.data("sector.index") 
                           circos.axis(h = "bottom", labels = NULL, sector.index = chr, 
                                       direction = "inside", 
                                       major.tick.percentage = 0.2) 
                           }
                         )
    

  #files=unlist(strsplit(de_Files,","))
  files=dir(indir, pattern = "*_vs_*", recursive = F, full.names = T)
  track.height=0.6/length(files)
  if(track.height>0.1){
    track.height=0.1
  }
  
    
  for(file in files){
    DE <- read.table(file,sep="\t",head=T,quote = "",stringsAsFactors=F)
    DE <- DE[DE$Chromosome %in% cytoBand$V1,]
    Ninf=subset(DE,!grepl("Inf",log2FoldChange))
    max_lfc=max(Ninf$log2FoldChange)
    min_lfc=min(Ninf$log2FoldChange)
    DE$log2FoldChange <- ifelse(DE$log2FoldChange=="-Inf", min_lfc, 
                                ifelse(DE$log2FoldChange=="Inf", max_lfc, DE$log2FoldChange)
                                )
    
    DE$color <- ifelse(DE$Regulation=="Up Regulation", "red", 
                       ifelse(DE$Regulation=="Down Regulation", "green", "grey")
                       )
    
    DE1=DE[DE$color=="grey",]
    DE2=DE[DE$color!="grey",]

    
    if(length(files)==1){
      circos.trackPlotRegion(factors = DE$Chromosome,track.height = 0.15,bg.border = "white",
                             ylim=c(min(as.numeric(DE$log2FoldChange)),max(as.numeric(DE$log2FoldChange))))
    }
    
    circos.trackPlotRegion(factors = DE$Chromosome,track.height = track.height,bg.border = "white",
                           ylim=c(min(as.numeric(DE$log2FoldChange)),max(as.numeric(DE$log2FoldChange))))
    
    circos.trackPoints(DE1$Chromosome, x = (DE1$Start.Site+DE1$End.Site)/2, y = DE1$log2FoldChange, 
                       pch = 16, cex=0.2, col = as.character(DE1$color))
    
    circos.trackPoints(DE2$Chromosome, x = (DE2$Start.Site+DE2$End.Site)/2, y = DE2$log2FoldChange, 
                       pch = 16, cex=0.2, col = as.character(DE2$color))
    
    circos.trackLines(DE2$Chromosome, x = (DE2$Start.Site+DE2$End.Site)/2, y = DE2$log2FoldChange, 
                      cex=0.15, col=as.character(DE2$color),type="h",baseline=0)
  }
  circos.clear()
}


get_compare=function(indir) {
  #files=unlist(strsplit(de_Files,","))
  files=dir(indir, pattern = "*_vs_*", recursive = F, full.names = T)
  compare <- c("Chromosome")
  for(file in files){
    contrast=sub("(^\\S+_vs_\\S+)\\.\\w+\\.\\w+", "\\1", basename(file), perl=TRUE)
    compare <- c(compare,contrast)
    #compare <- append(compare,contrast)
  }
  return(compare)
}


get_lgd=function(x) {
  ##legend
  # discrete
  lgd_points = Legend(at = c("Up", "Down","Nodiff"), type = "points", 
                      legend_gp = gpar(col = c("red","green","grey")), 
                      labels_gp = gpar(fontsize = 5), 
                      title_position = "topleft", 
                      title_gp = gpar(fontsize = 7), 
                      title = "mRNA")
  # track
  lgd_tracks = Legend(at = x, 
                      legend_gp = gpar(fill = "white"), 
                      labels_gp = gpar(fontsize = 5), 
                      title_position = "topleft", 
                      title_gp = gpar(fontsize = 7), 
                      title = "outside-in:")
  
  lgd_list_vertical = packLegend(lgd_points, lgd_tracks)
  return(lgd_list_vertical)
}


main=function(conf){
    if(conf != ""){
        source(conf)
    }
    pdf(paste(outdir,"genomeCircos.pdf",sep="/"))
    a<-dev.cur()
    png(paste(outdir,"genomeCircos.png",sep="/"))
    dev.control("enable")

    plot.new()
    circle_size = unit(1, "npc") # snpc unit gives a square region
    pushViewport(viewport(x = 0, y = 0.5, width = unit(0.8, "npc"), 
                      height = unit(0.8, "npc"), 
                      just = c("left", "center")))
    par(omi = gridOMI(), new = TRUE)
    plot_circos(cytoBand,indir)
    upViewport()
    
    compare <- get_compare(indir)
    lgd_list_vertical <- get_lgd(compare)
    draw(lgd_list_vertical, x = unit(0.9, "npc"), y = unit(0.75, "npc"), just="right")  		    
 
    dev.copy(which=a)
    dev.off()
    dev.off()
}

argv <- commandArgs(TRUE)
main(argv[1])


#indir <- "example/input"
#cytoBand <- "example/input/cytoband.txt"
#outdir <- "example/output"
