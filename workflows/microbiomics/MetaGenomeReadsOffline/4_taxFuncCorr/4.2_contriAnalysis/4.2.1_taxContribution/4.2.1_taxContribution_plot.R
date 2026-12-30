#!/usr/bin/env Rscript
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(magrittr)))
suppressWarnings(suppressMessages(library(tidyfst)))
suppressWarnings(suppressMessages(library(stringr)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(reshape2)))
#suppressWarnings(suppressMessages(library(plyr)))

#-functions----
# read mapdf
Map <- function(mapdir, map){
  mapdf <- fread(paste0(mapdir,"/",map))
  mapdf <- setDF(mapdf)
  colnames(mapdf) <- c("RawSampleID", "NewSampleName", "Group")
  return(mapdf)
}

# calculate abundance
taxa_summarise <- function(dt,samples,method="RC",group_by){
  UseMethod('taxa_summarise')
} 
taxa_summarise.default <- function(dt,samples,method="RC",group_by="phylum"){   
  levels <- c("domain","phylum","class","order","family","genus","species")
  if(! group_by[1] %in% levels){stop("ERROR: choose group_by from phylum, class, order, family, genus, species! ")}
  
  if(method == "RC"){
    dt[!"",lapply(.SD,sum),on=group_by[1],by=group_by,.SDcols=samples]
  }else if(method == "PPM"){
    dt[ 
      j=c(.SD[,group_by,with=F], lapply(.SD[,samples,with=F],function(x){x/sum(x)*10^6})),
      .SDcols=c(group_by,samples)
    ][
      i=!"",
      j=lapply(.SD, function(x){sum(x)}),
      on=group_by[1],
      by=group_by,
      .SDcols=samples
    ]
  }else if(method == "RPKM"){
    dt[ 
      j=c(.SD[,group_by,with=F], lapply(.SD[,samples,with=F],function(x){x/length/sum(x)*10^9})),
      .SDcols=c(group_by,samples)
    ][
      i=!"",
      j=lapply(.SD, function(x){sum(x)}),
      on=group_by[1],
      by=group_by,
      .SDcols=samples
    ]
  }else if(method == "TPM"){
    dt[ 
      j=c(.SD[,group_by,with=F], lapply(.SD[,samples,with=F],function(x){x/length})),
      .SDcols=c(group_by,samples)
    ][
      j=c(.SD[,group_by,with=F], lapply(.SD[,samples,with=F],function(x){x/sum(x)*10^6 })),
      .SDcols=c(group_by,samples)
    ][
      i=!"",
      j=lapply(.SD, function(x){sum(x)}),
      on=group_by[1],
      by=group_by,
      .SDcols=samples
    ]
  }
}
taxa_summarise.fst_table <- function(dt,samples,method="RC",group_by="phylum"){   
  dt <- dt %>% select_fst(cols=c(samples,group_by,"length")) 
  taxa_summarise.default(dt,samples,method,group_by)
}

## KEGG_L3
filterfunc.KEGG <- function(abdDT, pathway, KO2PWY_path, KEGG_L3_path) {
  KO2PWY <- str_split(readLines(KO2PWY_path), "\t", simplify = F)
  
  data <- fread(KEGG_L3_path, header = T, select = c("KEGG_L3", "description")) %>%
    in_dt(,
          `:=`(L3 = str_c(KEGG_L3, " | ", str_split_fixed(description, "; ", n = 3)[, 3])
               )
          ) %>%
    select_dt(-description) %>%
    filter_dt(KEGG_L3 %chin% pathway) %>%
    select_dt(KEGG_L3)
  
  KO_contain <<- sapply(1:length(KO2PWY), function(x) {
    if (any(data[, 1] == KO2PWY[[x]][1])) {
      return(KO2PWY[[x]][-1])
    } else {
      return(NA)
    }
  }, simplify = TRUE) %>%
    unlist() %>%
    unique() %>%
    na.omit()
  KO_contain <- KO_contain[nchar(KO_contain) > 0]
  
  abdDT <- abdDT[KEGG_KO != ""] %>% 
    filter_dt(str_split(KEGG_KO, pattern = ",", simplify = T)[,1] %chin% c(KO_contain))
}

# extract data from fst
Subfst <- function(indir, mapdf, fst, abundance, database, level, level2, pathway){
  geneMT <- parse_fst(fst)
  # replace K+5digits into ko+5digits
  if(level2 == "L3"){
    KEGG_L3_path <- paste0(indir, "/", database,"_",level2,"_RPK.tsv")
    level2 <- "KO"
    abdDT <- taxa_summarise(dt = geneMT, 
                            samples = mapdf$RawSampleID, 
                            method = abundance, 
                            group_by = c(level, paste0(database, "_", level2))
                            )
    abdDT <- filterfunc.KEGG(abdDT, pathway,
                             KO2PWY_path, 
                             KEGG_L3_path = KEGG_L3_path)
  }else{
    abdDT <- taxa_summarise(dt = geneMT, 
                            samples = mapdf$RawSampleID, 
                            method = abundance, 
                            group_by = c(level, paste0(database, "_", level2))
    )
    Index <- apply(abdDT[,2], 1, function(x){grepl(pathway,x,ignore.case = T)})
    abdDT <- abdDT[Index,] 
  }
  abdDT <- abdDT[,!2]
  return(abdDT)
}

# process data and top N
ProcDT <- function(abdDT, level, mapdf, normal, topN){
  # merge data by level
  abdDT <- abdDT[, lapply(.SD, sum), by=level]
  abdDF <- setDF(abdDT)
  # normalization
  if(!is.logical(normal)){
    stop("normal shoud be logical value: T or F!!!")
  }else{
    if(normal){
      abdDF[,mapdf$RawSampleID] <- apply(abdDF[,mapdf$RawSampleID, drop = F], 2, 
                                         FUN = function(x){if(sum(x)==0){x}else{x/sum(x)}}) %>% 
        round(., digits = 6) %>% 
        as.data.frame()
    }
  }
  # topN
  abdDF$sum <- rowSums(abdDF[,mapdf$RawSampleID, drop = F])
  abdDF <- abdDF[order(abdDF$sum,decreasing = T), ,drop = F]
  if(length(abdDF[, 1]) > topN){
    abdDF <- abdDF[1:topN, ,drop = F]
  }
  abdDF <- abdDF[order(abdDF$sum,decreasing = F), ,drop = F]
  abdDF$sum <- NULL
  colnames(abdDF)[2:ncol(abdDF)] <- mapdf$NewSampleName
  return(abdDF)
}

# main
main <- function(conf){
  if(conf != ""){
    source(conf)
  }else{
    mapdir <- indir
  }
  mapDf <- Map(mapdir, map)
  # KEGG_L3_path <- paste0(indir, "/", database,"_",level2,"_RC.tsv")
  abdDt <- Subfst(indir, mapdf = mapDf, fst = fst, abundance = abundance,
                  database = database, level = level, level2 = level2,
                  pathway = pathway)
  # if abdDt is empty data table, then what should we do? 
  # abdDf <- ProcDT(abdDT = abdDt, level = level,mapdf = mapDf, normal, topN)
  abdDf_full <- ProcDT(abdDT = abdDt, level = level,mapdf = mapDf, normal, topN=length(abdDt$species)+1)
  # fwrite(abdDf, file = paste0(outdir,"/data.tsv"), quote = F, sep = "\t",col.names = T)
  fwrite(abdDf_full, file = paste0(outdir,"/data.tsv"), quote = F, sep = "\t",col.names = T)
  abdDf_topN<-tail(abdDf_full,topN)
  topN <-nrow(abdDf_topN)   ##fix 2023.06.02 by M05
  plotdata <- melt(abdDf_topN,id="species")
  plotdata$Group <- rep(mapDf$Group,each=topN)
  col=c(color.ls$NEJM)[1:length(levels(factor(plotdata$species)))]
  col2=c(color.ls$NPG)[1:length(levels(factor(plotdata$Group)))]
  lines_x<-plyr::count(mapDf$Group)$freq
  x1=0.5
  x2<-c()
  ll<-length(lines_x)
  for(i in 1:ll){
      x1<-x1+lines_x[i]
      x2<-c(x2,x1)
  }
  lines_x<-data.frame(wt=x2,l=lines_x)
  pdf(paste0(outdir,"/",pathway,"_taxContribution.pdf"))
  p <- ggplot(plotdata,aes(x=variable,y=value, fill = species))+
      geom_col(position="stack",width = 1)+ 
      geom_rug(aes(x=variable,color=Group),plotdata,outside=TRUE,sides="b",length = unit(0.000, "npc"))+
      coord_cartesian(clip = "off")+
      scale_fill_manual(values=col)+
      scale_color_manual(values=col2)+
      scale_y_continuous(expand=c(0,0))+
      labs(x='',y='Relative Abundance')+
      theme_bw()+guides(fill = guide_legend(order = 1), color = guide_legend(order = 2,))
    ypp<-ggplot_build(p)$layout$panel_scales_y[[1]]$range$range[2]/40
    for(i in 1:ll){
       p <-p+ geom_rect(xmin=lines_x[i,1]-lines_x[i,2],xmax=lines_x[i,1],ymax=0,ymin=-ypp,fill=color.ls$NPG[i])
    }
   p <- p + geom_vline(aes(xintercept = wt),lines_x[1:(ll-1),]) +
       theme(panel.grid =element_blank(),axis.text.x =element_text(vjust=-600*ypp),axis.ticks.x = element_blank())
  print(p)
  dev.off()
  svg(paste0(outdir,"/",pathway,"_taxContribution.svg"))
    print(p)
  dev.off()
  system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",outdir,"/",pathway,"_taxContribution.png ",outdir,"/",pathway,"_taxContribution.pdf"))
}

color.ls <- list(
    'NPG' = c(
        "#E54B34", "#4CBAD4", "#009F86", "#3B5387", "#F29A7F", "#8491B3", "#91D1C1",
                "#DC0000", "#7E6047", "#CCCCCC", "#BC8B83", "#33ADAD", "#347988", "#9F7685",
                "#C1969A", "#8BB0BB", "#CE8662", "#B04929", "#A59487", "#E3907E", "#D46F5B",
                "#41B4C1", "#278C87", "#726486", "#DA988C", "#88A0B7", "#B9AC91", "#C63517",
                "#927A66", "#DBAEA4", "#97A4AB", "#21A69A", "#3A6688", "#C98882", "#A593A7",
                "#8EC0BE", "#D85935", "#985738", "#B9AFA9", "#E67059", "#E5BFB9", "#B2CED4",
                "#779F99", "#747A87", "#F2DCD5", "#A7ABB3", "#C1D1CD", "#DCA5A5", "#7E7770",
                "#CCCCCC"
    ),
    'NEJM' = c(
                "#BB3B28", "#0072B4", "#E08626", "#1F854D", "#7876B1", "#6E99AC", "#DC91FF",
                "#ED4C97", "#905B6E", "#A07C74", "#928A3C", "#587F7F", "#7487AF", "#A897D5",
                "#E970C9", "#D6435F", "#A86463", "#7C7E95", "#BA9554", "#52826E", "#858BB0",
                "#99A2C1", "#E39AE4", "#E26E95", "#747291", "#C2916E", "#6E8856", "#758298",
                "#8198AE", "#CCAAEA", "#EC82BF", "#C96265", "#BB7B72", "#5A93B4", "#E0B383",
                "#528569", "#9494B1", "#8DA3AC", "#EEC8FF", "#ED9DC2", "#90767F", "#A08E8A",
                "#928E67", "#6C7F7F", "#929BAF", "#BFB6D5", "#E9ACD9", "#D68D9B", "#A88686",
                "#898A95"
    ))
#-runing----
args <- commandArgs(TRUE)
if(length(args) > 0){
  print("run script offline.")
  conf <- args[1]
  main(conf)
}else{
  print("run script online.")
}

