#!/usr/bin/env Rscript
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(magrittr)))
suppressWarnings(suppressMessages(library(pheatmap)))# pheatmap:::cluster_mat
suppressWarnings(suppressMessages(library(ape)))
suppressWarnings(suppressMessages(library(igraph)))
suppressWarnings(suppressMessages(library(rjson)))
suppressWarnings(suppressMessages(library(rsvg)))
suppressWarnings(suppressMessages(library(stringr)))
suppressWarnings(suppressMessages(library(RColorBrewer)))
# functions----
# read map.tsv
Map <- function(mapdir, map){
  mapFile <- paste0(mapdir,"/",map)
  mapdf <- fread(file = mapFile)
  mapdf <- setDF(mapdf) #DT-->DF
  colnames(mapdf) <- c("RawSampleID", "NewSampleName", "Group")
  return(mapdf)
}

# read and preprocess taxa table
Taxa <- function(indir, level, abundance, mapdf, delUnanno){
  # read taxa table
  if(!(level %in% c("phylum", "class", "order", "family", "genus", "species"))){
    stop("level should take value: phylum, class, order, family, genus or species!!!")
  }else if(!(abundance %in% c("RC","RPKM","PPM","TPM"))){
    stop("abundance should take value: RC, RPKM, PPM, TPM")
  }else{
    taxaFile <- paste0(indir,"/taxa_table_",level,"_",abundance,".tsv")
    taxadf <- fread(taxaFile)[,.(.SD[,1],.SD[,mapdf$RawSampleID,with = F])]
    setDF(taxadf) #DT-->DF
    rownames(taxadf) <- taxadf[,1]
    taxadf <- taxadf[, -1, drop = F]
  }
  # delete no annotation
  if(!is.logical(delUnanno)){
    stop("normal shoud be logical value: T or F!!!")
  }else{
    if(delUnanno){
      pattern_del = paste0("^[Uu]nclassified|^[Uu]ncultured|",
                           "^[Uu]nidentified|^[Uu]ncultivated|Other|",
                           "^Incertae|^Unknow|^[Uu]nassigned|[Uu]nclassified")
      taxadf = taxadf[which(!grepl(pattern_del, rownames(taxadf))), , drop = F]
    }
  }
  colnames(taxadf) <- mapdf[colnames(taxadf) %in% mapdf$RawSampleID, "NewSampleName"]
  return(taxadf)
}

# calculate Average within each group and select top N taxa
topAg <- function(taxadf,topN){
  if(topN < nrow(taxadf)){
    taxadf$sum <- apply(taxadf, 1, FUN = sum)
    taxadf <- taxadf[order(taxadf$sum, decreasing = T), ,drop = F]
    taxadf <- taxadf[,-ncol(taxadf), drop = F]
    subtaxadf <- taxadf[1:topN, , drop = F] %>% 
      round(., digits = 6)
  }else{
    taxadf$sum <- apply(taxadf, 1, FUN = sum)
    taxadf <- taxadf[order(taxadf$sum, decreasing = T), ,drop = F]
    taxadf <- taxadf[,-ncol(taxadf), drop = F]
    subtaxadf <- taxadf
  }
}
subTaxa <- function(taxadf, mapdf, group){
  if(group){
    grp <- unique(mapdf$Group)
    for(i in 1:length(grp)){
      subGrp <- mapdf[mapdf$Group %in% grp[i],"NewSampleName"]
      taxadf[,grp[i]] <- apply(taxadf[, subGrp, drop = F], 1, mean)
    }
    taxa_SeprDf <- taxadf[,grp]
    taxadf = taxadf[which(rowSums(taxadf) > 0), , drop = F] #delete rows with full of 0
    subtaxadf <- topAg(taxadf = taxa_SeprDf, topN = topN)
    return(subtaxadf)
  }else{
    taxadf = taxadf[which(rowSums(taxadf) > 0), , drop = F]
    subtaxadf <- topAg(taxadf = taxadf, topN = topN)
    return(subtaxadf)
  }
}

# scale for display value difference well within a group
dflog10 <- function(df){
  df[df>0] <- log10(df[df>0])
  df
}
Valscale <- function(taxadf, scale){
  if(!scale %in% c("none", "log10", "row", "col")){
    stop("scale should take value: none, log10, row, col!!!")
  }else{
    if(nrow(taxadf) < 2 || ncol(taxadf) < 2){
      scale <- "none"
    }
    taxadf <- switch(scale, 
                     none = taxadf,
                     row = apply(taxadf, 1, FUN = function(x){
                       y=(x-mean(x, na.rm = T))/sd(x, na.rm = T)
                       return(y)}) %>% 
                       t(),
                     col = apply(taxadf, 2, FUN = function(x){
                       y=(x-mean(x, na.rm = T))/sd(x, na.rm = T)
                       return(y)}),
                     log10 = dflog10(taxadf)
    ) %>% as.data.frame()
  }
  return(taxadf)
}

# clustering
RowColCluster <- function(taxadf, rowClusterMethod, colClusterMethod){
  # row clustering
  if(rowClusterMethod != "none"){
    if(nrow(taxadf) < 2) {
      rowPhylo <- list(messages="The number of taxon is too low to cluster, please be sure that rowClusterMethod is 'none'!!!")
    }else{
      rowTree <- pheatmap:::cluster_mat(taxadf, 
                                        distance = "euclidean", 
                                        method = rowClusterMethod)
      taxadf <- taxadf[rowTree$order, , drop = FALSE]
      rowPhylo <- as.phylo(rowTree)
    }
  } else {
    rowPhylo <-  ""
  }
  # col clustering
  if(colClusterMethod != "none"){
    if(ncol(taxadf) < 2) {
      colPhylo <- list(messages="The number of sample is too low to cluster, please be sure that rowClusterMethod is 'none'!!!")
    }else{
      colTree <-  pheatmap:::cluster_mat(t(taxadf), 
                                       distance = "euclidean", 
                                       method = colClusterMethod)
      taxadf <- taxadf[, colTree$order, drop = FALSE]
      colPhylo <- as.phylo(colTree)
    }
  } else {
    colPhylo <-  ""
  }
  return(list(taxadf = taxadf, rowPhylo = rowPhylo, colPhylo = colPhylo))
}

# build group info and convert it to string of json format
GrpInfo2json <- function(taxadf, mapdf, group){
  if(group){
    grp <- colnames(taxadf)
  }else{
    grp <- mapdf[match(colnames(taxadf), mapdf$NewSampleName), "Group"]
  }
  grpInfo <- data.frame(data = colnames(taxadf),group = grp,stringsAsFactors = F)
  # construct new index of group in json file
  grpIndex <- c(1)
  for(i in 1:length(grp)){
    ifelse(grp[i+1] == grp[i],
           grpIndex[i+1] <- grpIndex[i],
           grpIndex[i+1] <- grpIndex[i] + 1)
  }
  grpInfo$index <- grpIndex
  tmpList <- list()
  for (i in 1:max(grpInfo$index)) {
    tmpList[[i]] <- list(group=unique(grpInfo[which(grpInfo$index %in% i),"group"]),
                         data=c(grpInfo[which(grpInfo$index %in% i),"data"],"xxxx")
                         )
  }
  grpJson <- toJSON(tmpList) %>% gsub(',\"xxxx\"','', .)
  return(grpJson)
}

# taxadf to json
data2json <- function(taxadf){
  taxadf_ori <- taxadf
  taxadf <- t(taxadf) %>% 
    data.frame(sample=row.names(.), ., stringsAsFactors = FALSE) %>% 
    rbind(c("sample",rownames(taxadf_ori)),.)
  colnames(taxadf) <- NULL
  rownames(taxadf) <- NULL
  # toJSON(taxadf) 
  taxaJson <- toJSON(taxadf)
  return(taxaJson)
}

# tree to json
Phylo2Json <- function(phylo, method, dimension){
  if(method == "none" || dimension < 2){
    phyloJson <- toJSON(phylo)
    return(phyloJson)
  }else{
    ftldf <- get.data.frame(ape::as.igraph.phylo(phylo))
    ftldf$length <- phylo$edge.length
    # step1: make all sublist with 2 layers
    fromNodes <- unique(ftldf$from)
    allList <- list()
    for(i in fromNodes){
      if(i == "Node1"){
        allList[[i]] <- list(name = "Node1", length = 0,children = list()) 
      }else{
        allList[[i]] <- list(name=i,
                             length=ftldf[match(i,ftldf$to),3],children=list())
      }
      pos <- which(ftldf$from %in% i)
      for(j in 1:length(pos)){
        if(ftldf[pos[j],2] %in% ftldf$from){
          allList[[i]]$children[[j]] <- list(name=ftldf[pos[j],2],
                                             length=as.numeric(ftldf[pos[j],3]),
                                             children=list())
        }else{
          allList[[i]]$children[[j]] <- list(name=ftldf[pos[j],2],
                                             length=as.numeric(ftldf[pos[j],3]))
        }
      }
    }
    # step2: place the lower sublist in the higher sublist
    toNodes <- intersect(ftldf$from,ftldf$to) %>% rev()
    for(i in toNodes){
      fnodes <- ftldf$from[which(ftldf$to %in% i)]
      for (j in 1:2) {
        if(i == allList[[fnodes]]$children[[j]]$name){
          allList[[fnodes]]$children[[j]] <- allList[[i]]
        }
      }
    }
    # compensate for the second layer without subnodes
    allList <- allList$Node1
    for(i in 1:2){
      if(is.null(allList$children[[i]]$children)){
        allList$children[[i]]$children <- list(allList$children[[i]])
      }
    }
    # list to Json
    phyloJson <- toJSON(allList)
    return(phyloJson)  
  }
}

# main
main <- function(conf){
  if(conf != ""){
    source(conf)
  }else{
    mapdir <- indir
  }
  mapDf <- Map(mapdir, map)
  for(level in level_a){
    for(abundance in abundance_a){
      taxaDfTreeList <- Taxa(indir, level, abundance, mapdf=mapDf, delUnanno) %>% 
        subTaxa(., mapdf = mapDf, group) %>% 
        Valscale(., scale) %>% 
        RowColCluster(., rowClusterMethod, colClusterMethod)
      #print(head(taxaDfTreeList$taxadf))
      taxaDf <- taxaDfTreeList$taxadf
      rowPhylo <- taxaDfTreeList$rowPhylo
      colPhylo <- taxaDfTreeList$colPhylo
      annotation_col =data.frame(Group=factor(mapDf$Group))
      rownames(annotation_col)=colnames(taxaDf)
      cols=c(c(brewer.pal(8,"Accent"),brewer.pal(12,"Set3"))[-4][-9][-9][-11],"#B87333", "#8B00FF", "#CCB38C", "#FF2400")[1:length(levels(factor(mapDf$Group)))]
      names(cols)=as.character(levels(factor(mapDf$Group)))
      ann_colors = list(Group=cols)
      width <- 7.5
      if(ncol(taxaDf)>30 && (ncol(taxaDf)/4) > width){width <- (ncol(taxaDf)/4)}
      # group to json           grpJson <- GrpInfo2json(taxadf=taxaDf, mapdf=mapDf, group)
      # taxadf to json          taxaJson <- data2json(taxadf=taxaDf) %>% stringr::str_replace_all(.,"\"([0-9.\\-]+)\"","\\1")
      # row tree to json        rowJson <- Phylo2Json(rowPhylo, method = rowClusterMethod, dimension = nrow(taxaDf))
      # col tree to json        colJson <- Phylo2Json(colPhylo, method = colClusterMethod, dimension = ncol(taxaDf))
      # group's order to json   grpOrderJson <- levels(as.factor(mapDf$Treat1)) %>% toJSON()
      # final Json string       finJson <- paste0('{\n','"group": ', grpJson,",\n",'"matrix": ', taxaJson,",\n",'"rowJSON": ', rowJson,",\n",'"colJSON": ', colJson,",\n",'"grouporder": ',grpOrderJson,"\n",'}')
      # output <- paste0(outdir,"/heatmap_",level,"_",abundance,".json")
      # cat(finJson, file = output, fill = FALSE, labels = NULL, append = FALSE)
      if (length(levels(factor(mapDf$Group)))<21) {
        p<-pheatmap(taxaDf, cluster_rows=T, cluster_cols=T,
         scale="row",border_color="grey",fontsize_row =7,
         color = colorRampPalette(rev(c("red","white","blue")))(200),
         clustering_method = "average",clustering_distance_rows = "correlation",
         angle_col=90,annotation_col = annotation_col,
         annotation_colors = ann_colors )}
      else{
        p<-pheatmap(taxaDf, cluster_rows=T, cluster_cols=T,
         scale="row",border_color="grey",fontsize_row =7,
         color = colorRampPalette(rev(c("red","white","blue")))(200),
         clustering_method = "average",clustering_distance_rows = "correlation",
         angle_col=90,fontsize_col =9)}
       pdf(paste0(outdir,"/heatmap.",level,"_",abundance,".pdf"),onefile=F,width=width,bg="white")
       print(p)
       dev.off()
       svg(paste0(outdir,"/heatmap.",level,"_",abundance,".svg"),onefile=F,width=width,bg="white")
       print(p)
       dev.off()
      system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",outdir,"/heatmap.",level,"_",abundance,".png ",outdir,"/heatmap.",level,"_",abundance,".pdf"))
    }
  }
}
# running----
args <- commandArgs(TRUE)
if(length(args) > 0){
  print("run script offline.")
  conf <- args[1]
  main(conf)
}else{
  print("run script online.")
}

