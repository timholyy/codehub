#!/usr/bin/env Rscript
suppressWarnings(suppressMessages(library(stringr)))
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(magrittr)))

# functions----
Map <- function(mapdir, map){
  mapFile <- paste0(mapdir,"/",map)
  mapdf <- fread(mapFile, col.names = c("RawSampleID", "NewSampleName", "Treat1"))
  setDF(mapdf)
  return(mapdf)
}

# read and preprocess taxa table
Taxa <- function(indir, abundance, mapdf, normal, delUnanno){
  # read taxa table
  if(!(abundance %in% c("RC","RPKM","PPM","TPM"))){
    stop("abundance should take value: RC, RPKM, PPM, TPM")
  }else{
    taxaFile <- paste0(indir,"/taxa_table_species_",abundance,".tsv")
    taxadf <- fread(taxaFile,select = c("taxonomy",mapdf$RawSampleID))
    setDF(taxadf) #DT-->DF
    rownames(taxadf) <- taxadf[,"taxonomy"]
    taxadf <- taxadf[,-1,drop=F]
  }
  # normalization
  if(!is.logical(normal)){
    stop("normal shoud be logical value: T or F!!!")
  }else{
    if(normal){
      taxadf <- apply(taxadf, 2, FUN = function(x){x/sum(x)}) %>% 
        round(., digits = 6) %>% 
        as.data.frame()
    }
  }
  # delete no annotation
  if(!is.logical(delUnanno)){
    stop("normal shoud be logical value: T or F!!!")
  }else{
    if(delUnanno){
      taxadf = taxadf[which(!grepl("^[Uu]nclassified", rownames(taxadf))), , drop=F]
    }
  }
  return(taxadf)
}

# add group mean into taxa data table, and split row names 
EnrichTaxa <- function(taxadf,mapdf){
  colnames(taxadf) <- mapdf[colnames(taxadf) %in% mapdf$RawSampleID, "NewSampleName"]
  # add group mean
  group <- unique(mapdf$Treat1)
  for(i in 1:length(group)){
    subgroup <- mapdf[mapdf$Treat1 %in% group[i],"NewSampleName"]
    taxadf[,group[i]] <- apply(taxadf[, subgroup, drop=F], 1, mean)
  }
  taxadf[,"All"] <- apply(taxadf[, mapdf$NewSampleName, drop = F], 1, mean)
  # taxon data table
  taxondf <- str_split_fixed(rownames(taxadf),";",7)
  colnames(taxondf) <- c("domain","phylum","class","order","family","genus","species")
  taxondf <- apply(taxondf,2,FUN = function(x){
                      gsub("Unclassified.*","Unclassified",x)}) %>%
    as.data.frame()
  # combine
  taxadf <- data.frame(taxondf,taxadf,row.names = NULL)
  return(taxadf)
}

# tmp Path
CrtTmpPath <- function(myPath){
  tmpPath <- paste0(myPath,"/kronaTmp_",round(runif(1,1,10000),digits = 0),"/")
  if(dir.exists(tmpPath)){
    while (dir.exists(tmpPath)) {
      oldTmpPath <- paste0(myPath,"/",dir(myPath,pattern = "tmp_"))
      tmpPath <- paste0(myPath,"/kronaTmp_",round(runif(1,1,10000),digits = 0),"/")
      if(all(tmpPath != oldTmpPath)){
        dir.create(tmpPath)
        break
      }
    }
  }else{
    dir.create(tmpPath)
  }
  return(tmpPath)
}

# write all data and subset into files
Data2csv <- function(taxadf, tmpPath){
  taxa <- c("domain","phylum","class","order","family","genus","species")
  splAndGrp <- colnames(taxadf)[!(colnames(taxadf) %in% taxa)]
  for(i in splAndGrp){
    subdf <- taxadf[, c(i, taxa), drop = F]
    output2 <- paste0(tmpPath,i,".csv")
    fwrite(subdf,file = output2,sep = "\t",quote = F,
           col.names = T,row.names = F)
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
  for(abundance in abundance_a){
    tmpPath <- CrtTmpPath(myPath = "/tmp")
    # data to the input of krona
    Taxa(indir, abundance, mapdf=mapDf, normal, delUnanno) %>% 
      EnrichTaxa(., mapdf = mapDf) %>% 
      Data2csv(., tmpPath=tmpPath)
    # krona analysis
    kInput <- paste0(tmpPath, 
                     c("All",unique(mapDf$Treat1),mapDf$NewSampleName), 
                     ".csv", collapse = " ")
    krona <- paste0("ktImportText ", kInput, " -o ",outdir,"/krona_",abundance,".html")
    system(krona)
    rmTmp <- paste0("rm -rf ",tmpPath)
    system(rmTmp)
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
