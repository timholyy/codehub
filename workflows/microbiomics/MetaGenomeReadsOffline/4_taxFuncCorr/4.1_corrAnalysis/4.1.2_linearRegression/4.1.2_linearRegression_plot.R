set.seed(666)
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(magrittr)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(RJSONIO)))
suppressWarnings(suppressMessages(library(ape)))

Map <- function(mapdir, map) {
  mapFile <- paste0(mapdir, "/", map)
  mapdf <- read.table(
    file = mapFile, header = T, sep = "\t",
    quote = "", stringsAsFactors = F, check.names = F, colClasses = 'character'
  )
  colnames(mapdf) <- c("RawSampleID", "NewSampleName", "Treat1")
  return(mapdf)
}

# read taxa table and func table
Taxa <- function(taxadir, abundance, mapdf, delUnanno) {
  # read taxa table

    taxaFile <- paste0(taxadir, "/", "taxa_table_species_RC.tsv")
    taxadf <- fread(taxaFile, select = c("species", mapdf$RawSampleID))
    setDF(taxadf) # DT-->DF
    rownames(taxadf) <- taxadf[, "species"]
    taxadf <- taxadf[, which(colnames(taxadf) %in% mapdf[, 1])]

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
      taxadf <- taxadf[which(!grepl(pattern_del, rownames(taxadf))), ]
    }
  }
  return(taxadf)
}
# read and preprocess func table
Func <- function(funcdir, database, level, abundance, mapdf) {
  allDb <- c(
    "CARD","CAZy","eggNOG","GO","KEGG","MCyc","MetaCyc","NCyc","PCyc","Pfam", 
    "PHI","SCyc","SwissProt","VFDB"
  )
  allLevel <- c("Accession","AMRgeneFamily","AROshortName","Category","Class","Disease","DrugClass","EC","Family",
                "Function","GeneName","HostSpecies","KO","L1","L2","L3","MolConnID","OG","PathogenSpecies","Pathway",
                "ResistanceMechanism","(sub)Family","VFID","VFname")
  # read func table
  if (!(database %in% allDb)) {
    stop("database should take value: CARD,CAZy,eggNOG,GO,KEGG,MCyc,MetaCyc,NCyc,PCyc
         Pfam,PHI,SCyc,SwissProt,VFDB!!!")
  } else if (!(level %in% allLevel)) {
    stop("level should take value: Accession,AMRgeneFamily,AROshortName,Category,Class,Disease,DrugClass,EC,Family,
         Function,GeneName,HostSpecies,KO,L1,L2,L3,MolConnID,OG,PathogenSpecies,Pathway,ResistanceMechanism,(sub)Family,
         VFID,VFname!!!")
  } else if (!(abundance %in% c("CPM", "RELAB", "RPK"))) {
    stop("abundance should take value: CPM, RELAB, RPK")
  } else {
    funcFile <- paste0(funcdir, "/", database, "_", level, "_", abundance, ".tsv")
    funcdf <- fread(funcFile)
    setDF(funcdf) # DT-->DF
    rownames(funcdf) <- funcdf[, 1]
    funcdf <- funcdf[, which(colnames(funcdf) %in% mapdf[, 1])]
  }
  return(funcdf)
}

# data frame of alpha diversity index
TFIndex <- function(taxadf, funcdf, mapdf, index, method, taxak, funck,
                    taxaCalDistMethod, funcCalDistMethod) {
  if (method == "alpha") {
    taxaIndex <- switch(index,
      Observed_species = estimateR(taxadf)[1, ],
      Chao1 = estimateR(taxadf)[2, ],
      ACE = estimateR(taxadf)[4, ],
      Shannon = diversity(taxadf, index = "shannon", base = exp(1)),
      Simpson = diversity(taxadf, index = "simpson"),
      Goods_coverage = 1 - rowSums(taxadf == 1) / rowSums(taxadf),
      Pielou_e = diversity(taxadf, index = "shannon", base = exp(1)) / log(specnumber(taxadf))
    )
  } else {
  if(abundance == "RC"){
    taxaeval <- rrarefy(taxadf, floor((min(colSums(t(taxadf)))) * 0.95))
  } else {
    taxaeval <- taxadf 
  }
    taxaDist <- vegdist(taxaeval, method = taxaCalDistMethod)
    taxaIndex <- pcoa(taxaDist, correction = "lingoes")$vectors[, as.numeric(taxak)]
  }
  if(abundance == "RC"){
    if (database %in% c("KEGG", "MetaCyc") && level %in% c("L1", "L2", "L3", "Pathway")) {
        funceval <- funcdf
    } else {
      funceval <- rrarefy(funcdf, floor((min(colSums(t(funcdf)))) * 0.95))
    }
  } else {
    funceval <- funcdf
  }
  funcDist <- vegdist(funceval, method = funcCalDistMethod)
  funcIndex <- pcoa(funcDist, correction = "lingoes")$vectors[, as.numeric(funck)]
  TFIndexs <- data.frame(
    ID = names(taxaIndex),
    group = mapdf$Treat1,
    taxaIndex = taxaIndex,
    funcIndex = funcIndex
  ) %>% t()
  TFIndexs <- data.frame(title = rownames(TFIndexs), TFIndexs) %>% as.data.frame()
  rownames(TFIndexs) <- colnames(TFIndexs) <- NULL
  TFIndexs
}

main <- function(conf) {
  if (conf != "") {
    source(conf)
  } else {
    mapdir <- indir
    taxadir <- indir
    funcdir <- indir
  }
  mapDf <- Map(mapdir, map)
  mkdir_cmd<-paste0("mkdir -p ",outdir,"/",database, "_", level)
  mkdir_cmd<-gsub("\\(sub\\)","sub_",mkdir_cmd)
  system(mkdir_cmd)
  output2<-paste0(outdir,"/",database, "_", level,"/linearRegression_")
  output2<-gsub("\\(sub\\)","sub_",output2)
  taxaDf <- Taxa(taxadir, abundance, mapdf = mapDf, delUnanno) %>% t()
  funcDf <- Func(funcdir, database, level, abundance, mapdf = mapDf) %>% t()
  TFIndexDf <- TFIndex(taxadf = taxaDf, funcdf = funcDf, mapdf = mapDf, index, method, taxak, funck, taxaCalDistMethod, funcCalDistMethod)
  write.table(TFIndexDf, file = paste0(output2, "index.tsv"), sep = "\t", row.names = F, quote = FALSE)

  # linear regression
  taxaIndex <- t(TFIndexDf[3, -1]) %>% as.numeric()
  funcIndex <- t(TFIndexDf[4, -1]) %>% as.numeric()
  funcLm <- lm(funcIndex ~ taxaIndex)
  x.df <- t(TFIndexDf[3, -1])
  x.df <- x.df[order(x.df)]
  conf_interval <- predict(funcLm,
    newdata = data.frame(x.df), interval = "confidence",
    level = 0.95
  )
  a <- round(funcLm$coefficients[[1]], digits = 6)
  b <- round(funcLm$coefficients[[2]], digits = 6)
  #y = a+(b*as.numeric(x.df))
  #print(taxaIndex)
  test = data.frame(x=taxaIndex,y=funcIndex)
  p <- ggplot(data = test, aes(x = x, y = y,color="#fe654c")) +
         stat_smooth(method = "lm",fill="blue",alpha=0.05)+
         geom_point(size=4,
                    alpha=0.7,
                    color="#fe654c")
  line <- ggplot_build(p)
  #print(line$data[[1]][2])
  line_df <- round(cbind(line$data[[1]][,2:3],line$data[[1]][,5],line$data[[1]][,4]), digits = 4)
  #line_df <- cbind(
  #  round(x, digits = 4),
    #round(rev(y), digits = 4), 
   # round(line$data[[1]][3], digits = 4),
   # round(line$data[[1]][4], digits = 4),
   # round(line$data[[1]][5], digits = 4)
  #)
  colnames(line_df) <- NULL
  line_df <- t(line_df)
  rownames(line_df) <- c("x", "y", "ci_pos", "ci_neg")
  print(class(line_df))
  list0 <- list()
  list_line <- list()
  for (i in seq(1:ncol(line_df))) {
    list0[[i]] <- line_df[,i]
  }
  list_line[["line"]] <- list0
  #list_line[["line"]] <- list(t(line_df))
  #print(list_line)
  ### func
  # func
  list_func <- list()
  Pvalue <- round(summary(funcLm)$coefficients[2, 4], digits = 6)
  list_func[["formula"]] <- paste0("y=", a, "+", b, "*x", "  Pvalue=", Pvalue)
  ### point
  scatter <- cbind(t(TFIndexDf[3, -1]), t(TFIndexDf[4, -1]))
  list1 <- list()
  list_point <- list()
  for (i in seq(1:nrow(scatter))) {
    list1[[i]] <- round(as.numeric(scatter[i, ]), digits = 4)
  }
  list_point[["scatter"]] <- list1
  p <- ggplot(data = test, aes(x = x, y = y)) +
         stat_smooth(method = "lm",fill="#fe654c",color="#fe654c",alpha=0.05)+
         geom_point(size=2,alpha=0.7,color="#3A4892")+
		 theme_bw()+theme(panel.grid =element_blank(),
		 axis.title.x=element_text(color = "black",size = 12),
         axis.title.y=element_text(color = "black", size = 12))+
		 xlab("Axis.1")+ylab("Axis.2")+
		 ggtitle(paste0("Func= ",list_func[["formula"]]))
  pdf(paste0(output2, "plot.pdf"))
  print(p)
  dev.off()
  svg(paste0(output2, "plot.svg"))
  print(p)
  dev.off()
  system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,"plot.png ",output2,"plot.pdf"))
  output_json <- list()
  output_json[["plot_data"]] <- c(list_line, list_point, list_func)
  json_df <- toJSON(output_json, pretty = TRUE)
#  cat(json_df, file = paste0(output2, "/linearRegression_data.json"))
}
## 开始运行
argv <- commandArgs(TRUE)
if (length(argv) == 1) {
  main(argv[1])
}
