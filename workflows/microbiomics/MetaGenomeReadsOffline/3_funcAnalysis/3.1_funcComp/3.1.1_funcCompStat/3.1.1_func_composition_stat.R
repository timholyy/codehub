#!/usr/bin/env Rscript
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(magrittr)))
suppressWarnings(suppressMessages(library(RColorBrewer)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(reshape2)))
suppressWarnings(suppressMessages(library(ggalluvial)))
suppressWarnings(suppressMessages(library(rsvg)))

  col_source=rep(c("#BB3B28", "#0072B4", "#E08626", "#1F854D", "#7876B1", "#6E99AC", "#DC91FF",
                   "#ED4C97", "#905B6E", "#A07C74", "#928A3C", "#587F7F", "#7487AF", "#A897D5",
                   "#E970C9", "#D6435F", "#A86463", "#7C7E95", "#BA9554", "#52826E", "#858BB0",
                   "#99A2C1", "#E39AE4", "#E26E95", "#747291", "#C2916E", "#6E8856", "#758298",
                   "#8198AE", "#CCAAEA", "#EC82BF", "#C96265", "#BB7B72", "#5A93B4", "#E0B383",
                   "#528569", "#9494B1", "#8DA3AC", "#EEC8FF", "#ED9DC2", "#90767F", "#A08E8A",
                   "#928E67", "#6C7F7F", "#929BAF", "#BFB6D5", "#E9ACD9", "#D68D9B", "#A88686",
                   "#898A95"),t=100)

# functions----
# read map.tsv
Map <- function(mapdir, map){
  mapFile <- paste0(mapdir,"/",map)
  mapdf <- read.table(file = mapFile, header = T, sep = "\t",
                      quote = "",stringsAsFactors = F, check.names = F, colClasses = 'character')
  colnames(mapdf) <- c("RawSampleID","NewSampleName", "Treat1")
  return(mapdf)
}

# read and preprocess func table
Func <- function(indir, database, level, abundance, mapdf, normal){
  allDb <- c("CARD","CAZy","eggNOG","GO","KEGG","MCyc","MetaCyc",
             "NCyc","PCyc","Pfam","PHI","SCyc","SwissProt","VFDB")
  allLevel <- c("AMRgeneFamily","AROshortName","DrugClass","ResistanceMechanism",
                "(sub)Family","Class","Family","Category","OG",
                "L1","L2","L3","EC","KO","Pathway","Accession",
                "Disease","Function","GeneName","HostSpecies",
                "MolConnID","PathogenSpecies","VFID","VFname")
  # read func table
  if(!(database %in% allDb)){
    stop("database should take value:CARD,CAZy,eggNOG,GO,KEGG,MCyc,MetaCyc,
             NCyc,PCyc,Pfam,PHI,SCyc,SwissProt,VFDB!!!")
  }else if(!(level %in% allLevel)){
    stop("level should take value: AMRgeneFamily,AROshortName,DrugClass,ResistanceMechanism,
                (sub)Family,Class,Family,Category,OG,
                L1,L2,L3,EC,KO,Pathway,Accession,
                Disease,Function,GeneName,HostSpecies,
                MolConnID,PathogenSpecies,VFID,VFname!!!")
  }else if(!(abundance %in% c("CPM", "RELAB", "RPK"))){
    stop("abundance should take value: CPM, RELAB, RPK!!!")
  }else{
    funcFile <- paste0(indir,"/",database,"_",level,"_",abundance,".tsv")
    funcdf <- fread(funcFile)[,.(.SD[,1],.SD[,mapdf$RawSampleID,with=F])]
    setDF(funcdf) #DT-->DF
    rownames(funcdf) <- funcdf[,1]
    funcdf <- funcdf[,-1, drop = F]
  }
  # normalization
  if(!is.logical(normal)){
    stop("normal shoud be logical value: T or F!!!")
  }else{
    if(normal){
      funcdf <- apply(funcdf, 2, FUN = function(x){x/sum(x)}) %>% 
        round(., digits = 6) %>% 
        as.data.frame()
    }
  }
  return(funcdf)
}

# calculate Average: None, Sepr_Avg, Oa_Avg and select top N func
topAg <- function(funcdf,topN){
  if(topN < nrow(funcdf)){
    funcdf$sum <- apply(funcdf, 1, FUN = sum)
    funcdf <- funcdf[order(funcdf$sum, decreasing = T), ,drop = F]
    funcdf <- funcdf[,-ncol(funcdf), drop = F]
    subfuncdf <- funcdf[1:topN, , drop = F]
    subfuncdf["Others", ] <- apply(funcdf[topN:nrow(funcdf), , drop = F], 2, FUN = sum)
    subfuncdf <- round(subfuncdf, digits = 8)
  }else{
    funcdf$sum <- apply(funcdf, 1, FUN = sum)
    funcdf <- funcdf[order(funcdf$sum, decreasing = T), ,drop = F]
    funcdf <- funcdf[,-ncol(funcdf), drop = F]
    subfuncdf <- funcdf
  }
}

subFunc <- function(funcdf, mapdf, process){
  group <- unique(mapdf$Treat1)
  if(length(process) > 1 || !is.character(process)){
    stop("process must be a string: None, Sepr_Avg or Oa_Avg!!!")
  }else{
    if(process == "None"){
      subfuncdf <- topAg(funcdf = funcdf, topN = topN)
      colnames(subfuncdf) <- mapdf[colnames(subfuncdf) %in% mapdf$RawSampleID, "NewSampleName"]
      return(subfuncdf)
    }else if(process == "Sepr_Avg"){
      for(i in 1:length(group)){
        subgroup <- mapdf[mapdf$Treat1 %in% group[i],"RawSampleID"]
        funcdf[,group[i]] <- apply(funcdf[, subgroup, drop = F], 1, mean)
      }
      func_SeprDf <- funcdf[,group, drop = F]
      subfuncdf <- topAg(funcdf = func_SeprDf, topN = topN)
      return(subfuncdf)
    }else if(process == "Oa_Avg"){
      for(i in 1:length(group)){
        subgroup <- mapdf[mapdf$Treat1 %in% group[i],"RawSampleID"]
        funcdf[,group[i]] <- apply(funcdf[, subgroup, drop = F], 1, mean)
      }
      funcdf[,"Oa_Avg"] <- apply(funcdf[,group, drop = F], 1, mean)
      func_OaDf <- funcdf[,"Oa_Avg", drop = F]
      subfuncdf <- topAg(funcdf = func_OaDf,topN = topN)
      return(subfuncdf)
    }else{
      stop("process must be a string: None, Sepr_Avg or Oa_Avg!!!")
    }
  }
}

# rank output
outRank <- function(funcdf, outsort){
  if(!(outsort %in% c("inc","dcr"))){
    stop("outsort should take value: inc or dcr!!! (inc: increase, dcr: decrease)")
  }else if(outsort == "dcr"){
    funcdf$sum <- apply(funcdf, 1, FUN = sum)
    funcdf <- funcdf[order(funcdf$sum, decreasing = T), ,drop = F]
    funcdf <- funcdf[,-ncol(funcdf), drop = F]
  }else if(outsort == "inc"){
    funcdf$sum <- apply(funcdf, 1, FUN = sum)
    funcdf <- funcdf[order(funcdf$sum, decreasing = F), ,drop = F]
     if(any("Others" == rownames(funcdf))){
        othersPos <- which("Others" == rownames(funcdf))
        if(othersPos == 1 && othersPos != nrow(funcdf)){
           funcdf <- funcdf[c(2:nrow(funcdf),1), ,drop=F]
        }else if(othersPos != 1 && othersPos != nrow(funcdf)){
           funcdf <- funcdf[c(1:(othersPos-1),(othersPos+1):nrow(funcdf),othersPos), ,drop=F]
        }  
    funcdf <- funcdf[,-ncol(funcdf), drop = F]
    }
  }
  funcdf<-funcdf
}

print_table <- function(database, level, mapDf, conf){
  source(conf)
  mkdir_cmd<-paste0("mkdir -p ",outdir,"/",database)
  system(mkdir_cmd)
  for(abundance in c("CPM", "RELAB", "RPK")){
    funcDf <- Func(indir, database, level, abundance, mapdf = mapDf, normal) %>%
      subFunc(., mapdf = mapDf, process = process) %>% 
      outRank(., outsort = "inc")
    if(nrow(funcDf) == 0 ){ break }
    output <- paste0(outdir, "/",database,"/",level,"_",abundance,"_summary.tsv")
    fwrite(data.frame(Term=rownames(funcDf),funcDf), file = output, sep = "\t", quote = F,col.names = T,row.names = F)
    df1=data.frame(Taxon = rownames(funcDf), funcDf)
    colnames(df1)[1]="func_anno"
    df2=melt(df1,id=c("func_anno"))
    df2=df2[order(df2$value,df2$variable,decreasing = F),]
    df2$func_anno=factor(as.character(df2$func_anno),levels=rev(rownames(df1)))
    col=rev(col_source[1:(topN+1)])
    num_x_text=max(nchar(colnames(df1)[-1]))
    output2 <- paste0(outdir, "/",database,"/",level,"_",abundance,"_summary")
    output2<-gsub("\\(sub\\)","sub_",output2)
    if (num_x_text >2) {angle=45;hjust=1;vjust=1}else{angle=0;hjust=0.5;vjust=1}
    p1<-ggplot(df2,aes(x = variable,stratum = func_anno,alluvium = func_anno,y = value*100,fill = func_anno)) +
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
    pdf(paste0(output2,".pdf"),width=11,height=8)
    print(p1)
    dev.off()
    svg(paste0(output2,".svg"),width=11,height=8)
    print(p1)
    dev.off()
    system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,".png ",output2,".pdf"))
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
  for(database in c("MCyc","NCyc","PCyc","SCyc")){
    for(level in c("Family","Pathway")){
      print_table(database, level, mapDf, conf)
    }
  }
  for(database in c("GO","KEGG","MetaCyc")){
    for(level in c("L1","L2")){
      print_table(database, level, mapDf, conf)
    }
  }
  database="MetaCyc"
    print_table(database, "Pathway", mapDf, conf)
    print_table(database, "EC", mapDf, conf)
  database="KEGG"
    print_table(database, "KO", mapDf, conf)
    print_table(database, "L3", mapDf, conf)
  database="PHI"
    for(level in c("Disease","Function","GeneName","HostSpecies","MolConnID","PathogenSpecies")){
      print_table(database, level, mapDf, conf)
    }
  database="VFDB"
    for(level in c("Category","VFID","VFname")){
      print_table(database, level, mapDf, conf)
    }
  database="CARD"
    for(level in c("AMRgeneFamily","AROshortName","DrugClass","ResistanceMechanism")){
      print_table(database, level, mapDf, conf)
    }
  database="CAZy"
    for(level in c("Class","Family","(sub)Family")){
      print_table(database, level, mapDf, conf)
    }
    print_table("eggNOG", "Category", mapDf, conf)
    print_table("eggNOG", "OG", mapDf, conf)
    print_table("Pfam", "Accession", mapDf, conf)
    print_table("SwissProt", "Accession", mapDf, conf)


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



