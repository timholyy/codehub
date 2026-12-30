#!/usr/bin/env Rscript
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(magrittr)))
suppressWarnings(suppressMessages(library(tidyfst)))
suppressWarnings(suppressMessages(library(stringr)))
suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(library(ggplot2)))
#-functions----
Map <- function(mapdir, map){
  mapdf <- fread(paste0(mapdir,"/",map))
  mapdf <- setDF(mapdf) 
  colnames(mapdf) <- c("RawSampleID", "NewSampleName", "Group")
  return(mapdf)
}


selMapInfoFile <- function(mapInfoDir, database){
  dbs <- c("CARD", "CAZy", "eggNOG", "GO", "KEGG", "MCyc",
           "MetaCyc", "NCyc", "PCyc", "PHI", "SCyc", "VFDB"
  )
  mapInfos <- c("CARD_aro_index.tsv.gz", "CAZyDB.08062022.fam-activities.tsv.gz",
                "e5.og_annotations_modified2.fst", "GO_desp.tsv.gz",
                "KEGG_pathways_to_KO.tsv", "MCyc_annotation.tsv.gz",
                "metacyc_pathways2EC.tsv", "NCyc_annotation.tsv.gz",
                "PCyc_annotation.tsv.gz", "phi-base_v4-13_modified2.tsv.gz",
                "SCyc_annotation.tsv.gz", "VFs.tsv.gz"
  )
  db_mapping <- data.frame(dbs = dbs, mapInfos = mapInfos)
  mapInfoFile <- db_mapping[dbs == database, "mapInfos"] %>% 
    paste0(mapInfoDir, "/", .)
  return(mapInfoFile)
}

## KEGG_L1 KEGG_L2 MetaCyc_L1 MetaCyc_L2
L1L2tolowIds <- function(pathway, database, level2, mapInfoDir, mapInfoFile){
  if(database == "KEGG"){
    mapFile4L1L2 <- paste0(mapInfoDir, "/KEGG_pathways_info.tsv")
    pathway <- ifelse(level2 == "L1", paste0("^", pathway), paste0("\\; ", pathway))
  }else{
    mapFile4L1L2 <- paste0(mapInfoDir, "/metacyc_superclass.tsv")
    pathway <- ifelse(level2 == "L1", paste0("^", pathway), paste0("\\|", pathway))
  }
  
  L3_Pathway <- fread(mapFile4L1L2, header = F, sep = "\t") %>%
    filter(apply(., 1, function(x){any(grepl(pathway, x, ignore.case = F))})) %>%  # 可能存在风险
    .[,1] %>% 
    unlist()
  lowIds <- str_split(readLines(mapInfoFile), "\t", simplify = F) %>%
    sapply(., function(x) {if(x[1] %in% L3_Pathway) x[-1]}) %>% 
    unlist() %>% 
    unique() %>%
    na.omit() %>% 
    .[. != ""]
  
  return(lowIds)
}

# gain low level Ids
gainLowIds <- function(database, mapInfoDir, mapInfoFile, pathway){
  if(database %in% c("CARD", "CAZy", "GO", "MCyc", "NCyc", "PCyc", "SCyc", "VFDB")){
    if(database == "CARD"){
      mapInfo <- fread(mapInfoFile, header = T, sep = "\t")
    }else if(database == "CAZy"){
      mapInfo <- fread(mapInfoFile, header = F, sep = "\t", select = c(1), col.names = c("Family"))
      mapInfo[, Class := gsub("([A-Z]+).*", "\\1", Family)]
    }else if(database == "VFDB"){
      mapInfo <- fread(mapInfoFile, header = T, sep = "\t", select = c("VFID","VF_Name","VFcategory"))
    }else{
      mapInfo <- fread(mapInfoFile, header = F, sep = "\t", select = c(1,3))
    }
    
    lowIds <- mapInfo %>% 
      filter(rowSums(. == pathway, na.rm = TRUE) > 0) %>% 
      .[, 1] %>%
      unlist()
  }else if(database %in% c("KEGG","MetaCyc")){
    if (level2 %in% c("L1","L2")) {
      lowIds <- L1L2tolowIds(pathway, database, level2, mapInfoDir, mapInfoFile)
    }else {
      lowIds <- str_split(readLines(mapInfoFile), "\t", simplify = F) %>% 
        sapply(., function(x) {if(pathway == x[1]) x[-1]}) %>% 
        unlist() %>% 
        unique() %>%
        na.omit() %>% 
        .[. != ""]
    }
  }else if(database == "eggNOG"){
    lowIds <- parse_fst(mapInfoFile) %>% 
      filter_dt(eggNOG_Category %in% pathway) %>% 
      .[,3] %>%
      unlist()
  }else if(database == "PHI"){
    lowIds <- fread(mapInfoFile, header = F, sep = "\t") %>% 
      filter(apply(., 1, function(x){pathway %in% x})) %>% 
      .[,1] %>% 
      unlist()
  }else{
    stop("Error in database type !!!")
  }
  return(lowIds)
}


#-main----
main <- function(conf){
  if(conf != ""){
    source(conf)
  }else{
    mapdir <- indir
    mapInfoDir <- "/home/database"
  }
  mapDf <- Map(mapdir, map)
  
  # gain lowIDs
  lowdbUnits <- c("CARD_AROaccession","CAZy_Family","eggNOG_OG","GO_L2",
                  "KEGG_KO","MCyc_Family","MetaCyc_EC","NCyc_Family",
                  "PCyc_Family","Pfam_Accession","PHI_MolConnID","SCyc_Family",
                  "SwissProt_Accession","VFDB_VFID")
  dbUnit <- paste0(database, "_", level2)
  if(dbUnit %in% lowdbUnits){
    lowIds <- pathway
  }else{
    dbUnit <- lowdbUnits[grepl(database,lowdbUnits)]
    mapInfoFile <- selMapInfoFile(mapInfoDir, database)
    lowIds <- gainLowIds(database, mapInfoDir, mapInfoFile, pathway)
  }
  
  # read original data and preprocess it
  abdDtOri <- paste0(indir, "/", dbUnit, "_RPK.tsv") %>% 
    fread(., header = T)
  samples <- colnames(abdDtOri)[-1]
  abdDtOri <- abdDtOri[, c(dbUnit) := gsub("unclassified", "g__unclassified.s__unclassified", .SD[[1]]), .SDcols = c(1)
                       ][, genus := gsub(".*\\|(.*)\\.(.*)", "\\1", .SD[[1]]), .SDcols = c(1)
                         ][, genus := gsub("__","_", genus)
                           ][, species := gsub(".*\\|(.*)\\.(.*)", "\\2", .SD[[1]]), .SDcols = c(1)
                             ][, species := gsub("__","_", species)
                               ][, c(dbUnit) := gsub("(.*)\\|.*", "\\1", .SD[[1]]), .SDcols = c(1)
                                 ] %>% 
              .[, .SD, .SDcols = c(1,length(.)-1,length(.),2:(length(.)-2))]
  
  # extract data table of lowIDs
  abdDt <- abdDtOri %>% 
    .[get(colnames(.)[1]) %in% lowIds, ] %>% 
    .[, .SD, .SDcols = c(level, samples)] %>% 
    .[, lapply(.SD,sum), by = c(level)] %>% 
    .[, sum := rowSums(.SD[,samples, with = F])] %>% 
    .[order(sum, decreasing = F), ] %>% 
    .[, sum := NULL]
  
  fwrite(abdDt, file = paste0(outdir,"/data.tsv"), quote = F, sep = "\t",col.names = T)
    abdDf_topN<-tail(abdDt,topN)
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

