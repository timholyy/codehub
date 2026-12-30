#!/usr/bin/env Rscript
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(magrittr)))
suppressWarnings(suppressMessages(library(ape)))
suppressWarnings(suppressMessages(library(vegan)))
suppressWarnings(suppressMessages(library(RJSONIO)))
suppressWarnings(suppressMessages(library(ggplot2)))
suppressWarnings(suppressMessages(library(RColorBrewer)))
set.seed(666)
# functions----
# read map.tsv
Map <- function(mapdir, map){
  mapFile <- paste0(mapdir,"/",map,sep="")
  mapdf <- read.table(file = mapFile, header = T, sep = "\t",
                      quote = "",stringsAsFactors = F, check.names = F, colClasses = 'character')
  colnames(mapdf) <- c("RawSampleID","NewSampleName","Group")
  return(mapdf)
}
# read taxa table and func table
Taxa <- function(taxadir, abundance, mapdf, delUnanno){
  # read taxa table
    taxaFile <- paste0(taxadir,"/","taxa_table_species_RC.tsv")
    taxadf <- fread(taxaFile,select = c("species",mapdf$RawSampleID))
    setDF(taxadf) #DT-->DF
    rownames(taxadf) <- taxadf[,"species"]
    taxadf <- taxadf[, which(colnames(taxadf) %in% mapdf[, 1])]
  
  # delete no annotation
  if(!is.logical(delUnanno)){
    stop("normal shoud be logical value: T or F!!!")
  }else{ 
    if(delUnanno){
      pattern_del = paste0("^[Uu]nclassified|^[Uu]ncultured|",
                           "^[Uu]nidentified|^[Uu]ncultivated|Other|",
                           "^Incertae|^Unknow|^[Uu]nassigned|[Uu]nclassified")
      taxadf = taxadf[which(!grepl(pattern_del, rownames(taxadf))), ]
    }
  } 
  return(taxadf)
}

Func <- function(funcdir, database, level, abundance, mapdf, normal){
  allDb <- c("CARD","CAZy","eggNOG","GO","KEGG","MCyc","MetaCyc","NCyc","PCyc","Pfam", 
             "PHI","SCyc","SwissProt","VFDB")
  allLevel <- c("Accession","AMRgeneFamily","AROshortName","Category","Class","Disease","DrugClass","EC","Family",
                "Function","GeneName","HostSpecies","KO","L1","L2","L3","MolConnID","OG","PathogenSpecies","Pathway",
                "ResistanceMechanism","(sub)Family","VFID","VFname")
  # read func table
  if(!(database %in% allDb)){
    stop("database should take value: CARD,CAZy,eggNOG,GO,KEGG,MCyc,MetaCyc,NCyc,PCyc
         Pfam,PHI,SCyc,SwissProt,VFDB!!!")
  }else if(!(level %in% allLevel)){
    stop("level should take value: Accession,AMRgeneFamily,AROshortName,Category,Class,Disease,DrugClass,EC,Family,
         Function,GeneName,HostSpecies,KO,L1,L2,L3,MolConnID,OG,PathogenSpecies,Pathway,ResistanceMechanism,(sub)Family,
         VFID,VFname!!!")
  }else if(!(abundance %in% c("CPM", "RELAB", "RPK"))){
    stop("abundance should take value: CPM, RELAB, RPK")
  }else{
    funcFile <- paste0(funcdir,"/",database,"_",level,"_",abundance,".tsv")
    funcdf <- fread(funcFile)
    funcdf$description <- NULL
    setDF(funcdf) #DT-->DF
    rownames(funcdf) <- funcdf[,1]
    funcdf <- funcdf[, which(colnames(funcdf) %in% mapdf[, 1])]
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
# procrustes
TFProcrustes <- function(taxadf, funcdf, T.dist, F.dist,method,k,abundance,database,level){
  # PCoA
  if( abundance == "RC" ){
    taxaeval <- (rrarefy(t(taxadf), floor((min(colSums(taxadf)))*0.95)))
  } else {
    taxaeval <- t(taxadf)
  }
  taxaDist <- vegdist(taxaeval, method = T.dist)
  funcDist <- vegdist(t(funcdf), method = F.dist)
  if (method == "PCoA"){
    taxaPN <- pcoa(taxaDist,correction = "lingoes")$vectors[,c(1:k)]
    funcPN <- pcoa(funcDist,correction = "lingoes")$vectors[,c(1:k)]
  } else if (method == "PCA"){
    taxaPN <- prcomp(taxaDist, scale = F)$rotation[,c(1:k)]
    funcPN <- prcomp(funcDist, scale = F)$rotation[,c(1:k)]
  } else if (method == "NMDS"){
    taxaPN <- monoMDS(taxaDist,k=as.numeric(k))
    taxaPN <- data.frame(Axis.1 = taxaPN$points[,1], Axis.2 = taxaPN$points[,2])
    funcPN <- monoMDS(funcDist,k=as.numeric(k))
    funcPN <- data.frame(Axis.1 = funcPN$points[,1], Axis.2 = funcPN$points[,2])
  }
  df1 <- cbind(colnames(taxadf),taxaPN)
  colnames(df1) <- c("SampleID","Axis.1","Axis.2")
  write.table(df1,file=paste0(outdir,"/",T.dist,"_species_",method,".tsv"),sep="\t",quote = FALSE,row.names = F)
  df2 <- cbind(colnames(funcdf),funcPN)
  colnames(df2) <- c("SampleID","Axis.1","Axis.2")
  write.table(df2,file=paste0(outdir,"/",F.dist,"_",level,"_",method,".tsv"),sep="\t",quote = FALSE,row.names = F)
  
  # procrustes rotation
  proc <- procrustes(X =funcPN, Y = taxaPN, symmetric = TRUE)
  prot <- protest(X =funcPN, Y = taxaPN, permutations = how(nperm = 999))
  proc$signif <- prot$signif
  return(proc)
}

main <- function(conf)
{
    if (conf != "") {
        source(conf)
    } else {
    mapdir <- indir
    taxadir <- indir
    funcdir <- indir
    }
    mapDf <- Map(mapdir, map)
    taxaDf <- Taxa(taxadir, abundance, mapdf=mapDf, delUnanno)
    funcDf <- Func(funcdir, database,level, abundance, mapdf=mapDf,normal = T)
    #taxaeval <- (rrarefy(t(taxaDf), floor((min(colSums(taxaDf)))*0.95)))
    #taxaDist <- vegdist(taxaeval, method = taxaCalDistMethod)
    #funcDist <- vegdist(t(funcDf), method = funcCalDistMethod)
    TFproc <- TFProcrustes(taxadf = taxaDf, funcdf = funcDf,
                           T.dist = taxaCalDistMethod,
                           F.dist = funcCalDistMethod,
                   database = database,
                               level = level,
                               abundance = abundance,
                               method = method,
                   k = k)
    lineDf <- data.frame(Group=mapDf$Group,
                         taxa_x=round(TFproc$Yrot[,1],digits = 4),
                             taxa_y=round(TFproc$Yrot[,2],digits = 4),
                         func_x=round(TFproc$X[,1],digits = 4),
                         func_y=round(TFproc$X[,2],digits = 4)) %>% 
      t(.) %>% 
      data.frame(title=rownames(.), .)
    #write.table(lineDf,quote = FALSE,file = paste0(outdir,"/plot_data.tsv"),sep = "\t",row.names = F)
    mkdir_cmd<-paste0("mkdir -p ",outdir,"/",database, "_", level)
    mkdir_cmd<-gsub("\\(sub\\)","sub_",mkdir_cmd)
    system(mkdir_cmd)
    Group=mapDf$Group
    if (length(levels(factor(Group)))> 20){
    col=rep(c("magenta4","tomato2","darkolivegreen1","royalblue1","firebrick1","palegoldenrod","grey30",
         "hotpink", "goldenrod4","forestgreen","thistle1","cyan2","maroon4","aquamarine","yellow",
         "grey60","darkred","lightpink","peru","lawngreen","indianred3","mediumseagreen","mediumorchid3",
         "orangered","chocolate2","slateblue","grey80","deepskyblue2","green","gray10"),t=100)[1:length(levels(factor(Group)))] 
    }else{
    col=c(c(brewer.pal(8,"Accent"),brewer.pal(12,"Set3"))[-4][-9][-9][-11],"#B87333", "#8B00FF", "#CCB38C", "#FF2400")[1:length(levels(factor(Group)))]    #Insufficient color
    }

    g <- unique(mapDf$Group)
        output3 = list()
    for (i in g){
      if(length(i)==1){
        df_i <- as.data.frame(lineDf[-1,which(lineDf[1,] == i)])
      }else{
        df_i <- lineDf[-1,which(lineDf[1,] == i)]
      }
      output = list()
      output0 = list()
      output1 = list()
      output2 = list()
      for (j in (1:length(colnames(df_i)))){
        output[["start"]] <- as.numeric(as.character(df_i[c(1,2),j]))
        output[["end"]] <- as.numeric(as.character(df_i[c(3,4),j]))
        output0[[j]] <- output
        output1 <- c(output1,output0)
      }
      output2[[i]] <- output1
      output3 <- c(output3,output2)
    }
    output_json = list()
    output_json[["plot_data"]] <- output3
    X <- data.frame(TFproc$rotation)
    output_json[["x_line"]] <- round(X[1,2]/X[1,1],digits=4)
    output_json[["y_line"]] <- round(X[2,2]/X[2,1],digits=4)
    json_df <- toJSON(output_json,pretty=TRUE)
    output2<-paste0(outdir,"/",database, "_", level)
    output2<-gsub("\\(sub\\)","sub_",output2)
    cat(json_df,file=paste0(output2,"/procrustes_data.json"))
    tlineDf<-t(lineDf[,-1])
    tlineDf<-data.frame(tlineDf,stringsAsFactors = F)
    tlineDf[,-1]=as.data.frame(lapply(tlineDf[,-1],as.numeric))
    #print(tlineDf)
    ##
    outDf <- data.frame(FP1=paste0(funcCalDistMethod,"_",level,"_",method,".tsv"),
                    FP2=paste0(taxaCalDistMethod,"_species_",method,".tsv"),
                    Num_included_dimensions=summary(TFproc)$k,
                    M12_squares=round(TFproc$ss,digits=4),
                    Pvalue=TFproc$signif)
    write.table(outDf,quote = FALSE,file = paste0(output2,"/procrustes_test.tsv"),sep="\t",row.names = F)
    labels = data.frame(x = mean(as.numeric(tlineDf$taxa_x)), y = min(as.numeric(tlineDf$func_y)), 
                        nid=paste0("Num included dimensions = ",summary(TFproc)$k), 
                        M=paste0("M^2 = ",round(TFproc$ss,digits=4)),P=paste("P = ",TFproc$signif))
    pdf(paste0(output2,"/procrustes_plot.pdf"))
    ff<-max(as.numeric(tlineDf$func_y),as.numeric(tlineDf$taxa_y)) - min(as.numeric(tlineDf$func_y),as.numeric(tlineDf$taxa_y))
#    print(ff)
    p <-ggplot(tlineDf)+geom_point(aes(x=taxa_x, y=taxa_y, colour=Group,fill=Group),pch=21)+
        geom_segment(aes(x=taxa_x,y=taxa_y,xend=func_x,yend=func_y,colour=Group))+
        geom_point(aes(x=func_x, y=func_y, colour=Group),pch=21,fill="#FFFFFF")+
        theme_bw()+ scale_color_manual(values=col)+scale_fill_manual(values=col)+
#        geom_text(data = labels, aes(x = x, y = y, label = nid), parse = FALSE)+
        geom_text(data = labels, aes(x = x, y = y - ff/20, label = M), parse = FALSE)+
        geom_text(data = labels, aes(x = x, y = y - ff/10, label = P), parse = FALSE)+
        theme(panel.grid =element_blank(),
          axis.title.x=element_text(color = "black",size = 12),
          axis.title.y=element_text(color = "black", size = 12))+
        xlab("Axis.1")+ylab("Axis.2")+
        ggtitle("Procrustes analysis ( permutation = 999 )")
    print(p)
    dev.off()
    svg(paste0(output2,"/procrustes_plot.svg"))
    print(p)
    dev.off()
    system(paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=",output2,"/procrustes_plot.png ",output2,"/procrustes_plot.pdf"))

}

## 开始运行
argv <- commandArgs(TRUE)
if (length(argv) == 1) {
    main(argv[1])
}
