
library(pathview)
library(magrittr)
library(dplyr)
library(openxlsx)
library(RCurl)
library(readr)
library(httr)
library(stringr)

print("2个args：|species|path|")
args <- commandArgs(T)
species <- as.character(args[1]) # hsa
path<-as.character(args[2])
setwd(path)
keggDBpath<- paste0(path,"/",species)
if (!dir.exists(keggDBpath)) {
ccc<-paste0("/database/KEGGdbMap/Data/",species," ")
system(paste0("cp -r ",ccc,path))
}


groupvs <- read.table("groupvs.txt", sep = "\t", header = FALSE, stringsAsFactors = F)
for (g in 1:nrow(groupvs)){
  tab <- unlist(strsplit(groupvs$V1[g], "_", perl = TRUE))
  tab <-tab[which(tab!="vs")]
  if (sum(!is.na(tab))==2){


print(groupvs$V1[g])
Diffpath<-paste0(path,"/",groupvs$V1[g])
pathway_folder<-paste0(path,"/报告及附件/",groupvs$V1[g],"/Pathway/map/")
   uplist <- read.table(paste0(Diffpath,"/up_list.txt"), sep = "\t", header = FALSE, stringsAsFactors = F,fill=T,quote="\"")%>% unique()
   downlist <- read.table(paste0(Diffpath,"/down_list.txt"), sep = "\t", header = FALSE, stringsAsFactors = F,fill=T,quote="\"")%>% unique()
   allko <- read.table(paste0(Diffpath,"/all.ko"), sep = "\t", header = FALSE, stringsAsFactors = F,fill=T,quote="\"")
      upko <- filter(allko, V1 %in% uplist$V1)
   downko <- filter(allko, V1 %in% downlist$V1)   
   if (species!="ko"){
   upko[,3]<-gsub(paste0(species,":"),"",upko$V2)
   downko[,3]<-gsub(paste0(species,":"),"",downko$V2)
   }else{
   upko[,3]<-upko$V2
   downko[,3]<-downko$V2
   }
   upko[,4]<-2
   downko[,4]<-0.1
   DiffKO<-rbind(downko,upko)
   colnames(DiffKO)<-c("ID","KOID","geneID","Ratio")
   DiffKO<-DiffKO[which(DiffKO$KOID!=""),]
#print(head(DiffKO))
   Ratio <- as.numeric(DiffKO$Ratio)-1 # #  fc >= 1;down fc < 1        
   names(Ratio) <-DiffKO$geneID
#print(Ratio)
   Diffkegg <- read.table(paste0(Diffpath,"/kegg.xls"), header = TRUE,,sep = "\t", stringsAsFactors = F,fill=T, quote = "", na.strings = "")
   #Diffkegg <- read.table(paste0(Diffpath,"/kegg.xls"), header = TRUE,sep = "\t", na.strings = "", stringsAsFactors = F, quote = "", fill = T)
   map2query <- Diffkegg[, 3:ncol(Diffkegg)]
    pathwayID <- map2query$Map_ID
    
  for (i in pathwayID) {  
   #pathway_folder <- "/database/wzhang/Omics/YAS202104222671-3/报告及附件/E_vs_C/Pathway/map"
   #keggDBpath<-"/database/wzhang/Omics/YAS202104222671-3/rno"
   setwd(keggDBpath)
   xml.file <- paste0(i,".xml")  
    pview<-paste0(i,".pathview.png")
          node.data <- node.info(xml.file)
     if (species!="ko"){
      plot.data.gene <- node.map(mol.data= Ratio , node.data,
                                 node.types="gene")
     }else{
           plot.data.gene <- node.map(mol.data= Ratio , node.data,
                                 node.types="ortholog")
     }
      plot.data.cpd <- node.map(mol.data= Ratio , node.data,
                                 node.types="compound")

      cols.ts.gene <- node.color(plot.data.gene, limit=1, bins=10)
      cols.ts.cpd <- node.color(plot.data.cpd, limit=1, bins=10)
      cols.ts.cpd[cols.ts.cpd=='#FFFFFF'] = '#BFFFBF'
      cols.ts.gene[cols.ts.gene=='#FFFFFF'] = '#BFFFBF'

      
      plot.data.gene <- plot.data.gene[!is.na(plot.data.gene$x),]
      plot.data.cpd <- plot.data.cpd[!is.na(plot.data.cpd$x),]
#plot.data.gene[which(plot.data.gene$all.mapped!=""),]
#plot.data.cpd[which(plot.data.cpd$all.mapped!=""),]

plotinfo<-rbind(plot.data.cpd[which(plot.data.cpd$all.mapped!=""),],plot.data.gene[which(plot.data.gene$all.mapped!=""),])
plotinfo<-plotinfo[,1:4]

infopath<-paste0(path,"/info/",groupvs$V1[g])
if (!dir.exists(infopath)) {

dir.create(paste0(path,"/info/"))
dir.create(infopath)

}

write.table(plotinfo,paste0(infopath,"/",i,".plotinfo.txt"),sep="\t",col.names=T,quote=F,row.names=F)

      plot.data.gene <- plot.data.gene[rowSums(plot.data.gene[,c("x","y","width","height")])!=4,]
      
      plot.data.cpd <- plot.data.cpd[rowSums(plot.data.cpd[,c("x","y","width","height")])!=4,]
   
            keggview.native(plot.data.gene = plot.data.gene,cols.ts.cpd = cols.ts.cpd,
                            plot.data.cpd = plot.data.cpd,
                        pathway.name = i, 
                        cols.ts.gene = cols.ts.gene,
                        out.suffix = "pathview",
                        same.layer = TRUE,
                        new.signature = FALSE,
                        plot.col.key = FALSE)
    }
    map <- list.files(keggDBpath,pattern = ".pathview")
    file.copy(map,pathway_folder)
    setwd(keggDBpath)
    file.remove(map)

    setwd(pathway_folder)
    files<-list.files(pathway_folder)
     for (f in files){
    newname<-sub(".pathview",'',f)
    file.rename(f,newname)}

}else if(sum(!is.na(tab))>2){
Diffpath<-paste0(path,"/",groupvs$V1[g])
pathway_folder<-paste0(path,"/报告及附件/",groupvs$V1[g],"/Pathway/map/")
   Diffkegg <- read.table(paste0(Diffpath,"/kegg.xls"), sep = "\t", header = TRUE, stringsAsFactors = F,fill=T)
   map2query <- Diffkegg[, 3:ncol(Diffkegg)]
    pathwayID <- map2query$Map_ID
    pathway_folder<-paste0(path,"/报告及附件/",groupvs$V1[g],"/Pathway/map/")
    setwd(keggDBpath)
    map <- list.files(keggDBpath,pattern = ".png")
    pathwayID2<-paste0(pathwayID,".png")
    nomap<-pathwayID2[which(!pathwayID2%in%map)]
    print(nomap)
    if(sum(which(!pathwayID2%in%map))!=0){
    write.table(nomap,"缺失图片.txt",row.names=F,col.names=F,quote=F,sep="\t",append=T)}
    file.copy(pathwayID2,pathway_folder)


  }
}
