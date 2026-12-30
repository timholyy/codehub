library(pathview)
library(magrittr)
library(dplyr)
library(stringr)
library(openxlsx)

mapDraw<-function(path,species){
  dbpath1 = "/database/KEGGdbMap/Data/"
  dbpath = paste0(dbpath1,species)
  setwd(path)
  resultdir <- list.dirs(getwd(),full.names = TRUE,recursive = FALSE)
  resultdir <- resultdir[grepl("_vs_|_",resultdir)]
  
  for(each in resultdir){
    print(each)
    diff_path = paste(each,"KEGG",sep="/")
    kegg_path = paste(each,"KEGG",sep="/")
    vsname = str_split(each,"/") %>% unlist
    vsname = vsname[length(vsname)]
    outdir = paste0(path, "/报告及附件/附件2\ Result/07.\ Lipid\ KEGG\ Analysis/",vsname,"/KEGG\ Map/")
    print(outdir)
    if(!dir.exists(outdir)) dir.create(outdir,recursive=TRUE)
    setwd(outdir)
    
    cpdid2cpd <- read.table(paste0(kegg_path,"/query.cpd"),header = FALSE,sep = '\t',fill = TRUE,quote = "",
                            stringsAsFactors = FALSE,check.names = TRUE)
    cpdid2cpd <- cpdid2cpd[which(! cpdid2cpd$V2==""),]
    
    # read diff data
    print("-----------------2")
    diff <- read.table(paste0(diff_path,"/info-diff.txt"), sep = "\t", header = FALSE, stringsAsFactors = F,quote="")
    
    if(sum(grepl("_vs_",vsname)>0)){
      names(diff) = c("Name","KEGG","FC","p.value")
    }else{
      names(diff) = c("Name","KEGG","p.value")
    }
    
    diff <- diff[which(diff$KEGG %in% cpdid2cpd$V2),]
    print("-----------------3")
    # read kegg enrichmet results
    print(paste0(kegg_path,"/query2map.txt"))
    KEGG <- read.csv(paste0(kegg_path,"/query2map.txt"), sep = "\t", header = TRUE, stringsAsFactors = F,quote="")
    print("-----------------3.2")
    KEGG <- KEGG[KEGG$Metabolite %in% diff$Name,]
    print("-----------------3.3")
    KEGG$Map_ID[KEGG$Map_ID==""] = NA
    print("-----------------3.4")
    KEGG = KEGG[! is.na(KEGG$Map_ID),]
    print("-----------------4")
    byx = merge(KEGG,diff,by.x="Metabolite",by.y="Name",all.x=TRUE)
    if(sum(grepl("_vs_",vsname)>0)){
      byx$diff = ifelse(byx$FC >1,"up","down")
    }else{
      byx$diff = rep("up",nrow(byx))
      byx$FC = rep("-",nrow(byx))
    }
    
    byx$type = rep("met",nrow(byx))
    byx = byx %>% dplyr::select("Metabolite","Map_ID","type","cpdID","diff","FC","p.value")
    byx <- byx[!(byx$Map_ID == "" | is.na(byx$Map_ID)),]
    colnames(byx) = c("geneid","pathway","type","KOCompid","diff","FC","Pvalue")
    pathwayID <- KEGG$Map_ID
    
    
    cpdid2cpd <- cpdid2cpd[match(diff$Name,cpdid2cpd$V1),]
    
    #fc调整
    
    if(sum(grepl("_vs_",vsname)>0)){
      cp <- unique(diff$KEGG)
      diff$fcnew <- as.numeric(diff$FC)
      diff$fcnew[diff$fcnew>1] = 2
      diff$fcnew[diff$fcnew<1] = -2
      for(j in 1:length(cp)){
        if( length(unique(diff[diff$KEGG %in% cp[j],]$fcnew)) >1){
          diff[diff$KEGG %in% cp[j],]$fcnew <- 0
        }
      }
      fc <- diff$fcnew
      names(fc) <- cpdid2cpd$V2
    }else{
      fc <- rep(0,nrow(diff))#diff$FC-1 #  fc >= 1;down fc < 1
      names(fc) <- cpdid2cpd$V2
    }
    pathwayID = unique(pathwayID)
    
    ### 绘图
    for (i in pathwayID) {
      xml.file <- paste0(i,".xml")
      png.file <- paste0(i,".png")
      pathpng.file <- paste0(i,".pathview.png")
      if(!file.exists(xml.file)){
        if(file.exists(paste(dbpath,xml.file,sep="/"))){
          file.copy(paste(dbpath,xml.file,sep="/"),xml.file)
          file.copy(paste(dbpath,png.file,sep="/"),png.file)
        }else{
          print(dbpath)
          print(xml.file)
          print(paste(dbpath,xml.file,"文件不存在数据库中，请进行补充！",sep="/"))
          next;
        }
      }else{
        print(paste(dbpath,xml.file,"下载成功",sep="/"))
      }
      node.data <- node.info(xml.file)
      plot.data.cpd=node.map(mol.data=fc, node.data,
                             node.types="compound")
      plot.data.cpd = plot.data.cpd %>% filter(!is.na(mol.data))
      cols.ts.cpd=node.color(plot.data.cpd, limit=1, bins=10,low = '#00DBFF',mid = "yellow",high = 'red')
      
      plot.data.cpd <- plot.data.cpd[!is.na(plot.data.cpd$x),]
      plot.data.cpd <- plot.data.cpd[rowSums(plot.data.cpd[,c("x","y","width","height")])!=4,]
      
      if (dim(plot.data.cpd)[1]==0){
        
        pathview(cpd.data = fc, pathway.id =i, species =species, out.suffix = "pathview", 
                 gene.idtype ="entrez", gene.annotpkg = NULL, kegg.native =TRUE,
                 map.null = FALSE,split.group =FALSE, map.symbol =TRUE,new.signature=FALSE)
      }else{
        tryCatch({
          keggview.native(plot.data.cpd = plot.data.cpd,
                          pathway.name = i,
                          cols.ts.cpd = cols.ts.cpd,
                          out.suffix = "pathview",
                          same.layer = TRUE,
                          new.signature = FALSE,
                          plot.col.key = FALSE)
        },error=function(e){
          #print("出现错误信息，请注意")
          file.remove(c(xml.file,pathpng.file,png.file))
        })
      }
      # 改名字，同时删除支持文件
      file.remove(c(xml.file,png.file))
      file.copy(pathpng.file,png.file)
      file.remove(c(xml.file,pathpng.file))
    }
    ##########  绘图结束
    # 单组内的分析结束
    # 删除数据
    pathviewfilelist = list.files(getwd(),pattern="pathview.png")
    file.remove(pathviewfilelist)
    setwd(path)
  }
}

args <- commandArgs(T)
path<-as.character(args[1])
species<-as.character(args[2])

mapDraw(path,species)
