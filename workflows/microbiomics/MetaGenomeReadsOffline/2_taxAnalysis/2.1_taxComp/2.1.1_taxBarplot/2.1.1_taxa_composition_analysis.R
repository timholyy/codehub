#!/usr/bin/env Rscript
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(magrittr)))
suppressWarnings(suppressMessages(library(RColorBrewer)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(reshape2)))
suppressWarnings(suppressMessages(library(ggalluvial)))
suppressWarnings(suppressMessages(library(rsvg)))
# functions----
# read map.tsv
Map <- function(mapdir, map) {
  mapFile <- paste0(mapdir, "/", map)
  mapdf <- read.table(
    file = mapFile, header = T, sep = "\t",
    quote = "", stringsAsFactors = F, check.names = F,
    colClasses = 'character'
  )
  colnames(mapdf) <- c("RawSampleID", "NewSampleName", "Group")
  return(mapdf)
}

# read and preprocess taxa table
Taxa <- function(indir, level, abundance, mapdf, normal, delUnanno) {
  # read taxa table
  if (!(level %in% c("phylum", "class", "order", "family", "genus", "species"))) {
    stop("level should take value: phylum, class, order, family, genus or species!!!")
  } else if (!(abundance %in% c("RC", "RPKM", "PPM", "TPM"))) {
    stop("abundance should take value: RC, RPKM, PPM, TPM")
  } else {
    taxaFile <- paste0(indir, "/taxa_table_", level, "_", abundance, ".tsv")
    taxadf <- fread(taxaFile)[, .(.SD[, 1], .SD[, mapdf$RawSampleID, with = F])]
    setDF(taxadf) # DT-->DF
    rownames(taxadf) <- taxadf[, 1]
    taxadf <- taxadf[, -1, drop=F]
  }
  # normalization
  if (!is.logical(normal)) {
    stop("normal shoud be logical value: T or F!!!")
  } else {
    if (normal) {
      taxadf <- apply(taxadf, 2, FUN = function(x) {
        x / sum(x)
      }) %>%
        round(., digits = 6) %>%
        as.data.frame()
    }
  }
  # delete no annotation
  if (!is.logical(delUnanno)) {
    stop("normal shoud be logical value: T or F!!!")
  } else {
    if (delUnanno) {
      pattern_del <- paste0(
        "^[Uu]nclassified|^[Uu]ncultured|",
        "^[Uu]nidentified|^[Uu]ncultivated|Other|",
        "^Incertae|^Unknow|^[Uu]nassigned|[Uu]nclassified"
      )
      taxadf <- taxadf[which(!grepl(pattern_del, rownames(taxadf))), , drop = F]
    }
  }
  return(taxadf)
}

# calculate Average: None, Sepr_Avg, Oa_Avg and select top N taxa
topAg <- function(taxadf, topN) {
  if (topN < nrow(taxadf)) {
    taxadf$sum <- apply(taxadf, 1, FUN = sum)
    taxadf <- taxadf[order(taxadf$sum, decreasing = T), , drop = F]
    taxadf <- taxadf[, -ncol(taxadf), drop = F]
    subtaxadf <- taxadf[1:topN, , drop = F]
    subtaxadf["Others", ] <- apply(taxadf[topN:nrow(taxadf), , drop = F], 2, FUN = sum)
    subtaxadf <- round(subtaxadf, digits = 8)
  } else {
    taxadf$sum <- apply(taxadf, 1, FUN = sum)
    taxadf <- taxadf[order(taxadf$sum, decreasing = T), , drop = F]
    taxadf <- taxadf[, -ncol(taxadf), drop = F]
    subtaxadf <- taxadf
  }
}

subTaxa <- function(taxadf, mapdf, process) {
  group <- unique(mapdf$Treat1)
  if (length(process) > 1 || !is.character(process)) {
    stop("process must be a string: None, Sepr_Avg or Oa_Avg!!!")
  } else {
    if (process == "None") {
      subtaxadf <- topAg(taxadf = taxadf, topN = topN)
      colnames(taxadf) <- mapdf[colnames(taxadf) %in% mapdf$RawSampleID, "NewSampleName"]
      return(subtaxadf)
    } else if (process == "Sepr_Avg") {
      for (i in 1:length(group)) {
        subgroup <- mapdf[mapdf$Treat1 %in% group[i], "RawSampleID"]
        taxadf[, group[i]] <- apply(taxadf[, subgroup, drop=F], 1, mean)
      }
      taxa_SeprDf <- taxadf[, group, drop = F]
      subtaxadf <- topAg(taxadf = taxa_SeprDf, topN = topN)
      return(subtaxadf)
    } else if (process == "Oa_Avg") {
      for (i in 1:length(group)) {
        subgroup <- mapdf[mapdf$Treat1 %in% group[i], "RawSampleID"]
        taxadf[, group[i]] <- apply(taxadf[, subgroup, drop=F], 1, mean)
      }
      taxadf[, "Oa_Avg"] <- apply(taxadf[, group, drop=F], 1, mean)
      taxa_OaDf <- taxadf[, "Oa_Avg", drop = F]
      subtaxadf <- topAg(taxadf = taxa_OaDf, topN = topN)
      return(subtaxadf)
    } else {
      stop("process must be a string: None, Sepr_Avg or Oa_Avg!!!")
    }
  }
}

# rank output
outRank <- function(taxadf, outsort) {
  if (!(outsort %in% c("inc", "dcr"))) {
    stop("outsort should take value: inc or dcr!!! (inc: increase, dcr: decrease)")
  } else if (outsort == "dcr") {
    taxadf$sum <- apply(taxadf, 1, FUN = sum)
    taxadf <- taxadf[order(taxadf$sum, decreasing = T), , drop = F]
    taxadf <- taxadf[, -ncol(taxadf), drop = F]
  } else if (outsort == "inc") {
    taxadf$sum <- apply(taxadf, 1, FUN = sum)
    taxadf <- taxadf[order(taxadf$sum, decreasing = F), , drop = F]
    othersPos <- which("Others" == rownames(taxadf))
    if(othersPos == 1 && othersPos != nrow(taxadf)){
      taxadf <- taxadf[c(2:nrow(taxadf),1), ,drop=F]
    }else if(othersPos != 1 && othersPos != nrow(taxadf)){
      taxadf <- taxadf[c(1:(othersPos-1),(othersPos+1):nrow(taxadf),othersPos), ,drop=F]
    }
    taxadf <- taxadf[, -ncol(taxadf), drop = F]
  }
}

# main
main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
  }
  mapDf <- Map(mapdir, map)
  col_source=rep(c("#BB3B28", "#0072B4", "#E08626", "#1F854D", "#7876B1", "#6E99AC", "#DC91FF",
                   "#ED4C97", "#905B6E", "#A07C74", "#928A3C", "#587F7F", "#7487AF", "#A897D5",
                   "#E970C9", "#D6435F", "#A86463", "#7C7E95", "#BA9554", "#52826E", "#858BB0",
                   "#99A2C1", "#E39AE4", "#E26E95", "#747291", "#C2916E", "#6E8856", "#758298",
                   "#8198AE", "#CCAAEA", "#EC82BF", "#C96265", "#BB7B72", "#5A93B4", "#E0B383",
                   "#528569", "#9494B1", "#8DA3AC", "#EEC8FF", "#ED9DC2", "#90767F", "#A08E8A",
                   "#928E67", "#6C7F7F", "#929BAF", "#BFB6D5", "#E9ACD9", "#D68D9B", "#A88686",
                   "#898A95"),t=100)
for(level in level_a){
    for(abundance in abundance_a){
      taxaDf <- Taxa(indir, level, abundance, mapdf = mapDf, normal, delUnanno) %>%
      subTaxa(., mapdf = mapDf, process = process) %>%
      outRank(., outsort = "inc")
      output <- paste0(outdir, "/taxa_summary_",level,"_",abundance)
      fwrite(data.frame(Taxon = rownames(taxaDf), taxaDf),
        file = paste0(output,".tsv"), sep = "\t", quote = F,
        col.names = T, row.names = F)
      df1=data.frame(Taxon = rownames(taxaDf), taxaDf)
      colnames(df1)[1]="taxa_name"
      df2=melt(df1,id=c("taxa_name"))
      df2=df2[order(df2$value,df2$variable,decreasing = F),]
      df2$taxa_name=factor(as.character(df2$taxa_name),levels=rev(rownames(df1)))
      col=rev(col_source[1:(topN+1)])
      num_x_text=max(nchar(colnames(df1)[-1]))
      if (num_x_text >2) {angle=45;hjust=1;vjust=1}else{angle=0;hjust=0.5;vjust=1}
      p1<- ggplot(df2,aes(x = variable,stratum = taxa_name,alluvium = taxa_name,y = value*100,fill = taxa_name)) +
           geom_alluvium(alpha=0.3,linetype=0,width=2/3) + geom_stratum(alpha = 1,linetype=0,width=2/3) + 
           scale_color_manual(values = col)+
           ylab("Relative Abundance (%)")+
           scale_fill_manual(values = col,guide = guide_legend(nrow =min(35,nrow(df1)), title = paste("Top ", topN," ",level,sep="")))+ 
           scale_x_discrete(expand = c(1/nrow(df1),1/nrow(df1)))+
           scale_y_continuous(expand = c(0.01,0.01))+
           theme_bw()+
           theme(axis.text.y = element_text(color = "black", size = 12),
                 axis.title.y = element_text(color = "black", size = 12),
                 axis.text.x = element_text(color = "black", size = 12,angle=angle,hjust=hjust,vjust=vjust),
                 axis.title.x = element_blank(),axis.ticks.x = element_blank(),
                 legend.justification = c(0,0.5),legend.position="right",
                 legend.text=element_text(face=c(rep("italic",t=nrow(df1)),"plain"),size=8),
                 legend.title = element_text(size=12),
                 panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
                 legend.key.width=unit(1,'cm'),legend.key.height=unit(0.5,'cm'),
                 plot.margin = unit(c(0.2,0.2,0,0.2),"cm")
                 )
      pdf(paste0(output,".pdf"),width=11,height=8)
      print(p1)
      dev.off()
      svg(paste0(output,".svg"),width=11,height=8)
      print(p1)
      dev.off()
      system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output,".png ",output,".pdf"))
      }
    }
}

# running----
args <- commandArgs(TRUE)
if (length(args) > 0) {
  print("run script offline.")
  conf <- args[1]
  main(conf)
} else {
  print("run script online.")
}

