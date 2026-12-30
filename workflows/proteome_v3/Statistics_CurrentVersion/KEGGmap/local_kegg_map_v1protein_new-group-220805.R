library(pathview)
library(magrittr)
library(dplyr)
library(openxlsx)
library(RCurl)
library(readr)
library(httr)
library(stringr)

print("3个args：species|path|type(g or o or e)")
args <- commandArgs(T)
species <- as.character(args[1]) # hsa
path<-as.character(args[2])
setwd(path)
typea<-as.character(args[3]) #g:gene;o:ortholog; e:entrezconvert

groupvs<-read.table("groupvs.txt",header=F)
groupvs<-as.character(groupvs$V1)
if(file.exists("oneway.txt")){
oneway<-read.table("oneway.txt",sep="\t",header=F, stringsAsFactors = F)
oneway<-gsub("\\|","_",oneway$V1)
oneway<-paste0(oneway,"_oneway")
groupvs<-c(groupvs,oneway)
}
keggDBpath<- paste0(path,"/",species)

if (!dir.exists(keggDBpath)) {
  ccc<-paste0("/database/KEGGdbMap/Data/",species," ")
  system(paste0("cp -r ",ccc,path))
}
allko<-read.table("all.ko",sep="\t",header=F, stringsAsFactors = F,fill=T)
if (typea=="g"){
  if(species == "ath"){
    allko$V2<- gsub(paste0(species,":"),"",allko$V2)
  }else{
    # else if(species == "fgr"){
    #   allko$V2<-as.numeric(str_extract_all(allko$V2, "(?<=G_).*$")) 
    #  }
    
    allko$V2<-as.numeric(gsub(paste0(species,":"),"",allko$V2))
  }
  allko$V2<-as.character(allko$V2)
}
for (aa in 1:sum(!is.na(groupvs))){
group<-groupvs[aa]
print(group)
diff_path <- paste0(path,"/",group)
#diff_path <-as.character(args[2]) # 1.txt   differential protein file(include foldchange) path
kegg_path <-paste0(path,"/",group,"/kegg")
#kegg_path <- as.character(args[3]) # Enrichment.txt   KEGG Enrichment resluts file path
#species <-  "mmu"
#diff_path <- "/database/qzhou/P20210803565/C_M_D_oneway/"
#kegg_path <- "/database/qzhou/P20210803565/C_M_D_oneway/kegg"
uniprot2entrez <- function(id){
  e_mail <- 'kgu@sibs.ac.cn' #Enter your email address here to help hosts troubleshoot issues
  us_er <- paste0('R ', e_mail)
  acc1 <- 'ACC' #Enter the starting accession id (e.g. 'ACC' for Uniprot accession)
  acc2 <- 'P_ENTREZGENEID' #Enter the target accession id (e.g. 'HPA_ID' for Human Protein Atlas accession)
  fmt <- 'tab' #Enter format (e.g. 'tab' for TSV)
  qry <- "A0A0B4J2F2" #Enter query term
  qry <- paste(id, collapse = ",")
  user_agent(us_er)
  r <- POST('https://www.uniprot.org/uploadlists/', body = list(from= acc1, to = acc2, format = fmt, query = qry), encode = "form")
  
  res <- content(r, type = "text",encoding='UTF-8')
  res <- read_tsv(res)
  names(res) <- c("uniprotid", "geneid")
  res$geneid <- as.character(res$geneid)
  
  return(res)
}
#folders diff_list/1.txt
folders1 <- diff_path
File1 <- list.files(folders1, full.names = T)
AnnoFiles <- paste0(folders1, "/1.txt$")

#KEGG_map_plot <- function(species,diff_path,kegg_path){
  
    setwd(keggDBpath)

    ### read kegg enrichmet results
    KEGG <- read.table(paste0(kegg_path,"/Enrichment.txt"), sep = "\t", header = TRUE, stringsAsFactors = F)
    pathwayID <- KEGG$Map_ID
    
    ### read diff data 
      diff <- try(read.table(paste0(diff_path,"/1.txt"), sep = "\t", header = TRUE, stringsAsFactors = F), silent = TRUE)
      if('try-error' %in% class(diff)) {
          cat ("==================没有差异================\n")
          diff <- read.table(paste0(diff_path,"/diff_list.txt"), sep = "\t", header = TRUE, stringsAsFactors = F)
          names(diff) <- c("proid")
          diff$Ratio <- 0
          #匹配allko的数据
          diff[,3]<-allko$V2[match(diff$proid,allko$V1)]
          #删除没有ko号的数据
          if(length(which(is.na(diff[,3])==TRUE))) diff<-diff[-which(is.na(diff[,3])==TRUE),]
          if(length(which(diff$V3==""))>0) diff<-diff[-which(diff$V3==""),]
          #提取Ratio
          Ratio<-diff$Ratio
          names(Ratio)<-diff[,3]  
          
      }else{
      if(ncol(diff) == 3 & !("ANOVA.p.value" %in% colnames(diff))){
        
        cat ("==================不是oneway的数据,sigAB+PVALUE================\n")    
        
        names(diff) <- c("proid", "Ratio", "pvalue")
        #处理有无
        if("up" %in% diff$Ratio|"down" %in% diff$Ratio){
          diff$Ratio <- str_replace_all(diff$Ratio, "up", "5")
          diff$Ratio <- str_replace_all(diff$Ratio, "down", "0.1")
        }
        
        diff$Ratio <- as.numeric(diff$Ratio)-1 # #  fc >= 1;down fc < 1        
        
        #处理差异    
        diff$Ratio[diff$Ratio>0] = 2
        diff$Ratio[diff$Ratio<0] = -2  
        #和allko第二列匹配 
        diff[,4]<-allko$V2[match(diff$proid,allko$V1)]
        #删除没有ko号的数据
        if(length(which(is.na(diff[,4])==TRUE))) diff<-diff[-which(is.na(diff[,4])==TRUE),]
        if(length(which(diff$V4==""))>0) diff<-diff[-which(diff$V4==""),]
        #提取Ratio
        Ratio<-diff$Ratio
        names(Ratio)<-diff[,4]
        
      }else if ("ANOVA.p.value" %in% colnames(diff)){
        #常规oneway是3列，修饰常规是5列，都带"ANOVA.p.value"
        if(ncol(diff) == 3){
          cat ("==================常规oneway的数据================\n")    
          names(diff) <- c("proid", "pvalue", "posthoc")
          #全部的oneway数据不标色
          diff$Ratio <- 0
          #匹配allko的数据
          diff[,5]<-allko$V2[match(diff$proid,allko$V1)]
          #删除没有ko号的数据
          if(length(which(is.na(diff[,5])==TRUE))) diff<-diff[-which(is.na(diff[,5])==TRUE),]
          if(length(which(diff$V5==""))>0) diff<-diff[-which(diff$V5==""),]
          #提取Ratio
          Ratio<-diff$Ratio
          names(Ratio)<-diff[,5]  
        }else if(ncol(diff) == 5){
          cat ("==================修饰oneway的数据================\n")    
          
          names(diff) <- c("proid", "AA", "pos","posthoc" , "pvalue" )
          #全部的oneway数据不标色
          diff$Ratio <- 0
          #匹配allko的数据
          diff[,ncol(diff)+1]<-allko$V2[match(diff$proid,allko$V1)]
          #删除没有ko号的数据
          if(length(which(is.na(diff[,ncol(diff)])==TRUE))) diff<-diff[-which(is.na(diff[,ncol(diff)])==TRUE),]
          if(length(which(diff[,ncol(diff)]==""))>0) diff<-diff[-which(diff[,ncol(diff)]==""),]
          
          #提取Ratio
          Ratio<-diff$Ratio
          names(Ratio)<-diff[,ncol(diff)]  
        }
      } else if (ncol(diff) == 5 & !("ANOVA.p.value" %in% colnames(diff))){
        cat ("==================修饰的数据================\n")    
        
        #修饰数据是5列
        #5列+"ANOVA.p.value"
        
        #diff <- read.table(paste0(diff_path,"/1.txt"), sep = "\t", header = TRUE, stringsAsFactors = F)
        names(diff) <- c("proid", "AA", "pos", "Ratio", "pvalue")
        #处理有无
        if("up" %in% diff$Ratio|"down" %in% diff$Ratio){
          diff$Ratio <- str_replace_all(diff$Ratio, "up", "5")
          diff$Ratio <- str_replace_all(diff$Ratio, "down", "0.1")
        }
        
        diff$Ratio <- as.numeric(diff$Ratio)-1 # #  fc >= 1;down fc < 1        
        
        #处理差异    
        diff$Ratio[diff$Ratio>0] = 2
        diff$Ratio[diff$Ratio<0] = -2 
        #和allko第二列匹配 
        diff[,6]<-allko$V2[match(diff$proid,allko$V1)]
        #删除没有ko号的数据
        if(length(which(is.na(diff[,6])==TRUE))) diff<-diff[-which(is.na(diff[,6])==TRUE),]
        if(length(which(diff$V6==""))>0) diff<-diff[-which(diff$V6==""),]
        #修饰重复ID，上下调不一致标黄色
        duplicatedID<-unique(diff$proid[which(duplicated(diff$proid)==TRUE)])
        for (h in 1:length(duplicatedID)){
          if(max(diff[which(diff$proid==duplicatedID[h]),"Ratio"])!=min(diff[which(diff$proid==duplicatedID[h]),"Ratio"])){
            diff[which(diff$proid==duplicatedID[h]),"Ratio"]<-0
          }
        }
        
        
        
        #提取Ratio
        Ratio<-diff$Ratio
        names(Ratio)<-diff[,6]
        
      }
    }
    
    bb<-c()
    for (i in pathwayID) {  
      xml.file <- paste0(i,".xml")  
      pview<-paste0(i,".pathview.png")
      if (!(pview %in% list.files(keggDBpath,pattern =".pathview.png"))){
        
        if(!(xml.file %in% list.files(keggDBpath,pattern =".xml"))){
          bb<-c(bb,xml.file)
          downpathwayid<-sub(species,"",i)
          download.kegg(pathway.id = downpathwayid, species = species, kegg.dir = keggDBpath,file.type=c("xml", "png"))
          download.kegg(pathway.id = downpathwayid, species = species, kegg.dir = ccc,file.type=c("xml", "png"))    
        }
        
        node.data <- node.info(xml.file)
        
        if(typea=="g"){
          plot.data.gene <- node.map(mol.data= Ratio , node.data,
                                     node.types="gene")
        }else if (typea=="o"){                           
          plot.data.gene <- node.map(mol.data= Ratio , node.data,
                                     node.types="ortholog",entrez.gnodes=FALSE)
        }
        if(length(AnnoFiles) > 0 ){
          cols.ts.gene <- node.color(plot.data.gene, discrete =T, limit=1, bins=2, low = "green", mid = "yellow", high = "red")
        }else{
          cols.ts.gene <- node.color(plot.data.gene, discrete =T, limit=1, bins=2)
        }
        if(typea=="g"){
          cols.ts.gene[cols.ts.gene=='#FFFFFF'] = '#BFFFBF'
        }else if (typea=="o"){ 
          cols.ts.gene[cols.ts.gene=='#FFFFFF'] = '#BFBFFF'
        }
        #cols.ts.gene <- node.color(plot.data.gene, discrete =T, limit=1, bins=2)
        #cols.ts.gene[cols.ts.gene=='#FFFFFF'] = '#BFFFBF'
        
        plot.data.gene <- plot.data.gene[!is.na(plot.data.gene$x),]
        plot.data.gene <- plot.data.gene[rowSums(plot.data.gene[,c("x","y","width","height")])!=4,]
        
        if (dim(plot.data.gene)[1]==0){
          if(species == "ath"){
            pathview(gene.data = Ratio, pathway.id =i, species =species, out.suffix = "pathview", 
                     gene.idtype ="tair", gene.annotpkg = NULL, kegg.native =TRUE,
                     map.null = FALSE,split.group =FALSE, map.symbol =TRUE,new.signature=FALSE) 
          }else{
            pathview(gene.data = Ratio, pathway.id =i, species =species, out.suffix = "pathview", 
                     gene.idtype ="entrez", gene.annotpkg = NULL, kegg.native =TRUE,
                     map.null = FALSE,split.group =FALSE, map.symbol =TRUE,new.signature=FALSE) 
          }
        }else{
          tryCatch({  
            keggview.native(plot.data.gene = plot.data.gene, 
                            pathway.name = i, 
                            cols.ts.gene = cols.ts.gene, 
                            out.suffix = "pathview",
                            same.layer = TRUE,
                            new.signature = FALSE,
                            plot.col.key = FALSE)
          },error=function(e){
            print("出现错误信息，请注意")
          })
        }
      }
    }

    pathway_folder <- paste0(kegg_path,"/map")
    if (!dir.exists(pathway_folder)) {
      dir.create(pathway_folder)
      }
    map <- list.files(keggDBpath,pattern = ".pathview")
    file.copy(map,pathway_folder)
    setwd(keggDBpath)
    file.remove(map)


    
    setwd(pathway_folder)
    files<-list.files(pathway_folder)
     for (f in files){
    newname<-sub(".pathview",'',f)
    file.rename(f,newname)
    }
#}
#setwd(keggDBpath)
#rmm<-list.files(keggDBpath,pattern =".pathview")
#file.remove(rmm)
#
     write.table(bb,paste0(path,"/下载的缺失图.txt"),sep="\t",quote=F,col.names=F)

#KEGG_map_plot(species,diff_path,kegg_path)
}

