#!/usr/bin/env Rscript
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(magrittr)))
suppressWarnings(suppressMessages(library(pheatmap)))# pheatmap:::cluster_mat
suppressWarnings(suppressMessages(library(ape)))
suppressWarnings(suppressMessages(library(igraph)))
suppressWarnings(suppressMessages(library(rjson)))
suppressMessages(suppressMessages(library(RColorBrewer)))

# functions----
# read map.tsv
Map <- function(mapdir, map){
  mapFile <- paste0(mapdir,"/",map)
  mapdf <- fread(file = mapFile)
  mapdf <- setDF(mapdf) #DT-->DF
  colnames(mapdf) <- c("RawSampleID", "NewSampleName", "Group")
  return(mapdf)
}

# read func table
Func <- function(indir, database, abundance, mapdf){
#  allDb <- c("CARD","CAZy","eggNOG","GO","KEGG","MCyc","MetaCyc","NCyc","PCyc","Pfam","PHI","SCyc","SwissProt","VFDB")
#  allLevel <- c("AMRgeneFamily","AROshortName","DrugClass","ResistanceMechanism","(sub)Family","Class","Family","Category","OG","L1","L2","L3","EC","KO","Pathway","Accession","Disease","Function","GeneName","HostSpecies","MolConnID","PathogenSpecies","VFID","VFname")
# read func table
#  if(!(database %in% allDb)){
#    stop("database should take value:CARD,CAZy,eggNOG,GO,KEGG,MCyc,MetaCyc,NCyc,PCyc,Pfam,PHI,SCyc,SwissProt,VFDB!!!")
#  }else if(!(level %in% allLevel)){
#    stop("level should take value: AMRgeneFamily,AROshortName,DrugClass,ResistanceMechanism,(sub)Family,Class,Family,Category,OG,L1,L2,L3,EC,KO,Pathway,Accession,Disease,Function,GeneName,HostSpecies,MolConnID,PathogenSpecies,VFID,VFname!!!")
#  }else if(!(abundance %in% c("RC","RPKM","TPM","PPM"))){
#    stop("abundance should take value: RC, RPKM, TPM, PPM!!!")
#  }else{
    funcFile <- paste0(indir,"/",database,"_",abundance,".tsv")
    funcdf <- fread(funcFile)[,.(.SD[,1],.SD[,mapdf$RawSampleID,with =F])]
    setDF(funcdf) #DT-->DF
    rownames(funcdf) <- funcdf[,1]
    funcdf <- funcdf[,-1, drop = F]
#  }
  colnames(funcdf) <- mapdf[colnames(funcdf) %in% mapdf$RawSampleID, "NewSampleName"]
 return(funcdf)
}

# calculate Average within each group and select top N func
topAg <- function(funcdf,topN){
  if(topN < nrow(funcdf)){
    funcdf$sum <- apply(funcdf, 1, FUN = sum)
    funcdf <- funcdf[order(funcdf$sum, decreasing = T), ,drop = F]
    funcdf <- funcdf[,-ncol(funcdf), drop = F]
    subfuncdf <- funcdf[1:topN, , drop = F] %>% 
      round(., digits = 6)
  }else{
    funcdf$sum <- apply(funcdf, 1, FUN = sum)
    funcdf <- funcdf[order(funcdf$sum, decreasing = T), ,drop = F]
    funcdf <- funcdf[,-ncol(funcdf), drop = F]
    subfuncdf <- funcdf
  }
}
subFunc <- function(funcdf, mapdf, group){
  if(group){
    grp <- unique(mapdf$Group)
    for(i in 1:length(grp)){
      subGrp <- mapdf[mapdf$Group %in% grp[i],"NewSampleName"]
      funcdf[,grp[i]] <- apply(funcdf[, subGrp, drop = F], 1, mean)
    }
    func_SeprDf <- funcdf[,grp]
    funcdf = funcdf[which(rowSums(funcdf) > 0), , drop = F] #delete rows with full of 0
    subfuncdf <- topAg(funcdf = func_SeprDf, topN = topN)
    return(subfuncdf)
  }else{
    funcdf = funcdf[which(rowSums(funcdf) > 0), , drop = F]
    subfuncdf <- topAg(funcdf = funcdf, topN = topN)
    return(subfuncdf)
  }
}

# scale for display value difference well within a group
dflog10 <- function(df){
  df[df>0] <- log10(df[df>0])
  df
}
Valscale <- function(funcdf, scale){
  if(!scale %in% c("none", "log10", "row", "col")){
    stop("scale should take value: none, log10, row, col!!!")
  }else{
    if(nrow(funcdf) < 2 || ncol(funcdf) < 2){
      scale <- "none"
    }
    funcdf <- switch(scale, 
                     none = funcdf,
                     row = apply(funcdf, 1, FUN = function(x){
                       y=(x-mean(x, na.rm = T))/sd(x, na.rm = T)
                       return(y)}) %>% t(),
                     col = apply(funcdf, 2, FUN = function(x){
                       y=(x-mean(x, na.rm = T))/sd(x, na.rm = T)
                       return(y)}),
                     log10 = dflog10(funcdf)
    ) %>% as.data.frame()
  }
  return(funcdf)
}

# clustering
RowColCluster <- function(funcdf, rowClusterMethod, colClusterMethod){
  # row clustering
  if(rowClusterMethod != "none"){
    if(nrow(funcdf) < 2) {
      rowPhylo <- list(messages="The number of funtion is too low to cluster, please be sure that rowClusterMethod is 'none'!!!")
    }else{
      rowTree <- pheatmap:::cluster_mat(funcdf, 
                                        distance = "euclidean", 
                                        method = rowClusterMethod)
      funcdf <- funcdf[rowTree$order, , drop = FALSE]
      rowPhylo <- as.phylo(rowTree)
    }
  } else {
    rowPhylo <-  ""
  }
  # col clustering
  if(colClusterMethod != "none"){
    if(ncol(funcdf) < 2) {
      colPhylo <- list(messages="The number of sample is too low to cluster, please be sure that rowClusterMethod is 'none'!!!")
    }else{
      colTree <-  pheatmap:::cluster_mat(t(funcdf), 
                                         distance = "euclidean", 
                                         method = colClusterMethod)
      funcdf <- funcdf[, colTree$order, drop = FALSE]
      colPhylo <- as.phylo(colTree)
    }
  } else {
    colPhylo <-  ""
  }
  return(list(funcdf = funcdf, rowPhylo = rowPhylo, colPhylo = colPhylo))
}

# build group info and convert it to string of json format
GrpInfo2json <- function(funcdf, mapdf, group){
  if(group){
    grp <- colnames(funcdf)
  }else{
    grp <- mapdf[match(colnames(funcdf), mapdf$NewSampleName), "Group"]
  }
  grpInfo <- data.frame(data = colnames(funcdf),group = grp,stringsAsFactors = F)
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
                         data=c(grpInfo[which(grpInfo$index %in% i),"data"],"xxxx"))
  }
  grpJson <- toJSON(tmpList) %>% gsub(',\"xxxx\"','', .)
  return(grpJson)
}

# funcdf to json
data2json <- function(funcdf){
  funcdf_ori <- funcdf
  funcdf <- t(funcdf) %>% 
    data.frame(sample=row.names(.), ., stringsAsFactors = FALSE) %>% 
    rbind(c("sample",rownames(funcdf_ori)),.)
  colnames(funcdf) <- NULL
  rownames(funcdf) <- NULL
  funcJson <- toJSON(funcdf)
  return(funcJson)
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
  } else {
    mapdir <- indir
  }
  mapDf <- Map(mapdir, map)
  for(database in database_a){
    mkdir_cmd<-paste0("mkdir -p ",outdir,"/",database)
    system(mkdir_cmd)
    funcDfTreeList <- Func(indir, database, abundance, mapdf=mapDf) %>% 
      subFunc(., mapdf = mapDf, group) %>% 
      Valscale(., scale) %>% 
      RowColCluster(., rowClusterMethod, colClusterMethod)
    funcDf <- funcDfTreeList$funcdf
    rowPhylo <- funcDfTreeList$rowPhylo
    colPhylo <- funcDfTreeList$colPhylo
    annotation_col =data.frame(Group=factor(mapDf$Group))
    rownames(annotation_col)=colnames(funcDf)
    cols=c(c(brewer.pal(8,"Accent"),brewer.pal(12,"Set3"))[-4][-9][-9][-11],"#B87333", "#8B00FF", "#CCB38C", "#FF2400")[1:length(levels(factor(mapDf$Group)))]
    names(cols)=as.character(levels(factor(mapDf$Group)))
    ann_colors = list(Group=cols)
    width <- 7.5
    if(ncol(funcDf)>30 && (ncol(funcDf)/4) > width){width <- (ncol(funcDf)/4)}
    # group to json  grpJson <- GrpInfo2json(funcdf=funcDf, mapdf=mapDf, group)
    # funcdf to json  funcJson <- data2json(funcdf=funcDf) %>% stringr::str_replace_all(.,"\"([0-9.\\-]+)\"","\\1")
    # row tree to json  rowJson <- Phylo2Json(rowPhylo, method = rowClusterMethod, dimension = nrow(funcDf))
    # col tree to json  colJson <- Phylo2Json(colPhylo, method = colClusterMethod, dimension = ncol(funcDf))
    # group's order to json  grpOrderJson <- levels(as.factor(mapDf$Treat1)) %>% toJSON()
    # final Json string  finJson <- paste0('{\n','"group": ', grpJson,",\n",'"matrix": ', funcJson,",\n",'"rowJSON": ', rowJson,",\n",'"colJSON": ', colJson,",\n",'"grouporder": ',grpOrderJson,"\n",'}')
    #output <- paste0(outdir,"/heatmap.json")
    #cat(finJson, file = output, fill = FALSE, labels = NULL, append = FALSE)
    output2<-paste0(outdir,"/",database,"/heatmap")
    pdf(paste0(output2,".pdf"),onefile=F,width=width,bg="white")
      if (length(levels(factor(mapDf$Group)))<21) {
        pheatmap(funcDf, cluster_rows=T, cluster_cols=T,
        scale="row",border_color="grey",fontsize_row =7,
        color = colorRampPalette(rev(c("red","white","blue")))(200),
        clustering_method = "average",clustering_distance_rows = "correlation",
        angle_col=90,annotation_col = annotation_col,
        annotation_colors = ann_colors )}
      else{
       pheatmap(funcDf, cluster_rows=T, cluster_cols=T,
        scale="row",border_color="grey",fontsize_row =7,
        color = colorRampPalette(rev(c("red","white","blue")))(200),
        clustering_method = "average",clustering_distance_rows = "correlation",
        angle_col=90,fontsize_col =9)}
    dev.off()
    svg(paste0(output2,".svg"),onefile=F,width=width,bg="white")
      if (length(levels(factor(mapDf$Group)))<21) {
        pheatmap(funcDf, cluster_rows=T, cluster_cols=T,
        scale="row",border_color="grey",fontsize_row =7,
        color = colorRampPalette(rev(c("red","white","blue")))(200),
        clustering_method = "average",clustering_distance_rows = "correlation",
        angle_col=90,annotation_col = annotation_col,
        annotation_colors = ann_colors )}
      else{
       pheatmap(funcDf, cluster_rows=T, cluster_cols=T,
        scale="row",border_color="grey",fontsize_row =7,
        color = colorRampPalette(rev(c("red","white","blue")))(200),
        clustering_method = "average",clustering_distance_rows = "correlation",
        angle_col=90,fontsize_col =9)}
    dev.off()
    system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".png ",output2,".pdf"))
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

# conf <- "3.1.3_func_heatmap_analysis.conf"

