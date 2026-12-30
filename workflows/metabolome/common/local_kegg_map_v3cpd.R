library(pathview)
library(magrittr)
library(dplyr)
library(stringr)
library(openxlsx)
args <- commandArgs(T)


propath <- as.character(args[1])  # 项目路径
species <- as.character(args[2]) # hsa
#dbpath = paste0("/database/KEGGdbMap/Data/",species)
#dbpath1 = as.character(args[3])
dbpath1 = "/database/KEGGdbMap/Data/"
#dbpath = paste0("/database/metabolome/KEGGdbMap/Data/",species)
dbpath = paste0(dbpath1,species)
setwd(propath)
resultdir <- list.dirs(getwd(),full.names = TRUE,recursive = FALSE)
resultdir <- resultdir[grepl("_vs_|_",resultdir)]

for(each in resultdir){
  print(each)
  diff_path = paste(each,"KEGG",sep="/")
  kegg_path = paste(each,"KEGG",sep="/")
  vsname = str_split(each,"/") %>% unlist
  vsname = vsname[length(vsname)]
  outdir = paste0(propath, "/报告及附件/附件2\ Result/05.\ Bioinformatics\ Analysis/KEGG\ Analysis/",vsname,"/KEGG\ Map/")
  print(outdir)
  if(!dir.exists(outdir)) dir.create(outdir,recursive=TRUE)
  setwd(outdir)

  cpdid2cpd <- read.table(paste0(kegg_path,"/query.cpd"),header = FALSE,sep = '\t',fill = TRUE,quote = "",
  stringsAsFactors = FALSE,check.names = TRUE)
  cpdid2cpd <- cpdid2cpd[which(! cpdid2cpd$V2==""),]

  # read diff data
  print("-----------------2")
  diff <- read.table(paste0(diff_path,"/info-diff.txt"), sep = "\t", header = FALSE, stringsAsFactors = F,quote="")
  #names(diff) = c("Name","FC","p.value")

  if(sum(grepl("_vs_",vsname)>0)){
    #byx$diff = ifelse(byx$FC >1,"up","down")
    names(diff) = c("Name","FC","p.value")
  }else{
    names(diff) = c("Name","p.value")
    #byx$diff = rep("up",nrow(byx))
    #byx$FC = rep("-",nrow(byx))
  }



  #diff <- diff[which(diff$KEGG %in% cpdid2cpd$V2),]
  diff <- diff[which(diff$Name %in% cpdid2cpd$V1),]
  print("-----------------3")
  # read kegg enrichmet results
  print(paste0(kegg_path,"/query2map.txt"))
  KEGG <- read.csv(paste0(kegg_path,"/query2map.txt"), sep = "\t", header = TRUE, stringsAsFactors = F,quote="")
  print("-----------------3.2")
  KEGG <- KEGG[KEGG$Metabolite %in% diff$Name,]
  print("-----------------3.3")
  #KEGG <- KEGG[KEGG$cpdID %in% diff$KEGG,]
  #KEGG <- KEGG[!(KEGG$Map_ID == "" | is.na(KEGG$Map_ID)),]
  KEGG$Map_ID[KEGG$Map_ID==""] = NA
  print("-----------------3.4")
  KEGG = KEGG[! is.na(KEGG$Map_ID),]
  print("-----------------4")
  #byy = merge(KEGG,diff,by.x="Metabolite",by.y="Name",all.y=TRUE)
  byx = merge(KEGG,diff,by.x="Metabolite",by.y="Name",all.x=TRUE)
  if(sum(grepl("_vs_",vsname)>0)){
    byx$diff = ifelse(byx$FC >1,"up","down")
  }else{
    byx$diff = rep("up",nrow(byx))
    byx$FC = rep("-",nrow(byx))
  }
  
  byx$type = rep("met",nrow(byx))
  byx = byx %>% select("Metabolite","Map_ID","type","cpdID","diff","FC","p.value")
  byx <- byx[!(byx$Map_ID == "" | is.na(byx$Map_ID)),]
  colnames(byx) = c("geneid","pathway","type","KOCompid","diff","FC","Pvalue")
  pathwayID <- KEGG$Map_ID

  #write.table(byx,file="diff_metresult.txt",sep="\t",row.names=FALSE)

  #job = "/home/zylu/miniconda3/bin/python /database/luzhenyu/KEGGdbMap/keggurl2html_v3.py -i diff_metresult.txt -o ./ "
  #job = "/home/zylu/miniconda3/bin/python /database/metabolome/KEGGdbMap/keggurl2html_v3.py -i diff_metresult.txt -o ./ "
  #print(getwd())
  #print(job)
  ### system(job)



  # change metaid to cpdid
  #cpdid2cpd <- cpdid2cpd[match(diff$KEGG,cpdid2cpd$V2),]
  cpdid2cpd <- cpdid2cpd[match(diff$Name,cpdid2cpd$V1),]
  if(sum(grepl("_vs_",vsname)>0)){
    fc <- as.numeric(diff$FC) #  fc >= 1;down fc < 1
    fc[fc>1] = 2
    fc[fc<1] = -2
    names(fc) <- cpdid2cpd$V2
  }else{
    fc <- rep(2,nrow(diff))#diff$FC-1 #  fc >= 1;down fc < 1
    names(fc) <- cpdid2cpd$V2
  }
  pathwayID = unique(pathwayID)
  #pathwayID = pathwayID[!pathwayID %in% c(paste0(species,"01100"),paste0(species,"01110"))]
  ### 绘图
  for (i in pathwayID) {
      xml.file <- paste0(i,".xml")
      png.file <- paste0(i,".png")
      pathpng.file <- paste0(i,".pathview.png")
      #xml.file <- paste0("osa00010",".xml")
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
      cols.ts.cpd=node.color(plot.data.cpd, limit=1, bins=10,low = '#00DBFF',high = 'red')
      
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
    setwd(propath)
}## 循环结束









#KEGG_map_plot <- function(species,diff_path,kegg_path){
  
    
    #setwd(paste0("/database/KEGGdbMap/Data/",species))
    
    
  
    
    
    

    
    #fc1 <- fc[which(fc>1|-1>fc)]
    # read map data and plot
    
    pathway_folder <- paste0(kegg_path, "/map")
    if (!dir.exists(pathway_folder)) {
      dir.create(pathway_folder)
      }
    map <- list.files(getwd(),pattern = ".pathview")
    file.copy(map,pathway_folder)
    file.remove(map)
    
  
#}

#KEGG_map_plot_cpd(species,diff_path,kegg_path)
#KEGG_map_plot(species,diff_path,kegg_path)
