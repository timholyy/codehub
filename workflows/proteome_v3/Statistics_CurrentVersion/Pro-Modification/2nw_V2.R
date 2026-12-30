library(stringr)
library(dplyr)
library(openxlsx)
library(Biostrings)

arg <- commandArgs(T)
pathPro <- arg[1]
pathMPro <- arg[2]

FCP <- as.numeric(arg[3])
FCMP <- as.numeric(arg[4])
path <- arg[5]
#path <- "D:\\联合\\P20201204162"
setwd(path)
groupvs <- read.table("groupvs.txt",header = F,sep = "\t",stringsAsFactors = F)
groupvs <- groupvs$V1

#按关联关系准备GO/KEGG蛋白list

#文件结构----
DirStructure <- function(groupCon){
  dir.create(str_c(groupCon,"/onlyMP"),recursive = T)
  dir.create(str_c(groupCon,"/bothPMP"),recursive = T)
  #dir.create(str_c(groupCon,"/PPI"),recursive = T)
  
}

# 按比较组循环
for(groupIndex in 1:length(groupvs)){
  groupCon <- groupvs[groupIndex]
  DirStructure(groupCon)
  # 0. Data Cleaning
  #蛋白数据----------------------------------------------------------------
  proData1 <- read.xlsx(str_c(pathPro,"/质谱鉴定和定量结果/附件1_蛋白质鉴定列表.xlsx"),
                        sheet=1,check.names = F)
print("附件1_蛋白质鉴定列表.xlsx")
  proData3Dif <- read.xlsx(str_c(pathPro,"/质谱鉴定和定量结果/附件3_蛋白质定量和差异分析列表.xlsx"),
                           sheet=str_c(groupCon,"显著性差异分析"),check.names = F)
  ncolPD3Dif <- ncol(proData3Dif)
  prosamples <- read.table(str_c(pathPro,'/samples.txt'),header = FALSE,sep = '\t',fill = TRUE,quote = "",
                           check.names = TRUE,stringsAsFactors = FALSE)
  
  #nSamples <- length(grep('intensity',colnames(proData3Exi),ignore.case = T)) #默认相同重复数
  nSamples <- grep(str_c(str_split(groupCon,"_vs_")[[1]][1],"_\\d+"),colnames(proData3Dif),ignore.case = T) %>% length()
  #总鉴定蛋白 MQ蛋白列名为Protein，PD蛋白列名为Accession
  if(colnames(proData1)[1]=="Protein"){
    allProList <- proData1$Protein
    #该组可定量蛋白  蛋白层面以蛋白id为基本标识，故 上调+下调+不显著==可定量
    quanProList <- proData3Dif$Protein
    #上调
    difUpPro <- proData3Dif$Protein[proData3Dif[,ncolPD3Dif]<0.05 & proData3Dif[,ncolPD3Dif-1]>FCP]
    #下调
    difDownPro <- proData3Dif$Protein[proData3Dif[,ncolPD3Dif]<0.05 & proData3Dif[,ncolPD3Dif-1]<(1/FCP)]
    #不显著 
    noDiffPro <- proData3Dif$Protein[proData3Dif[,ncolPD3Dif]>=0.05 | (proData3Dif[,ncolPD3Dif-1]<=FCP & proData3Dif[,ncolPD3Dif-1]>=(1/FCP))]  %>% unique()
    
  }else if(colnames(proData1)[1]=="Accession"){
    allProList <- proData1$Accession
    #该组可定量蛋白  蛋白层面以蛋白id为基本标识，故 上调+下调+不显著==可定量
    quanProList <- proData3Dif$Accession
    #上调
    difUpPro <- proData3Dif$Accession[proData3Dif[,ncolPD3Dif]<0.05 & proData3Dif[,ncolPD3Dif-1]>FCP]
    #下调
    difDownPro <- proData3Dif$Accession[proData3Dif[,ncolPD3Dif]<0.05 & proData3Dif[,ncolPD3Dif-1]<(1/FCP)]
    #不显著 
    noDiffPro <- proData3Dif$Accession[proData3Dif[,ncolPD3Dif]>=0.05 | (proData3Dif[,ncolPD3Dif-1]<=FCP & proData3Dif[,ncolPD3Dif-1]>=(1/FCP))]  %>% unique()
    
  }
  #PD标记数据没有有无，故只考虑mq
  #红有绿无
  if(str_c(groupCon,"有无差异分析") %in% getSheetNames(str_c(pathPro,"/质谱鉴定和定量结果/附件3_蛋白质定量和差异分析列表.xlsx"))){
    proData3Exi <- read.xlsx(str_c(pathPro,"/质谱鉴定和定量结果/附件3_蛋白质定量和差异分析列表.xlsx"),
                             sheet=str_c(groupCon,"有无差异分析"),check.names = F)
    if(TRUE %in% grepl("LFQ.intensity.",colnames(proData3Exi))){
      tmp <- proData3Exi[,paste0("LFQ.intensity.",prosamples[which(prosamples[,3] == str_split(groupCon,"_vs_")[[1]][1]),2])] %>% 
                           apply(1,function(x){sum(is.na(x))==length(x)})
    }else{
      tmp <- proData3Exi[,prosamples[which(prosamples[,3] == str_split(groupCon,"_vs_")[[1]][1]),2]]  %>% apply(1,function(x){sum(is.na(x))==length(x)})
    }
    #红有
    difExiPro <- proData3Exi$Protein[!tmp]
    #绿无
    difInePro <- proData3Exi$Protein[tmp]
  }else{
    #红有
    difExiPro <- c()
    #绿无
    difInePro <- c()
  }
  
  #
  #修饰数据---------------------------------------------------------------
  MProData1 <- read.xlsx(str_c(pathMPro,"/质谱鉴定和定量结果/附件1_修饰肽段鉴定列表.xlsx"),
                         sheet=1,check.names = F)
  MProData2Dif <- read.xlsx(str_c(pathMPro,"/质谱鉴定和定量结果/附件2_修饰肽段显著性差异分析列表.xlsx"),
                            sheet=str_c(groupCon,"显著性差异分析"),check.names = F)
  ncolMPD2Dif <- ncol(MProData2Dif)
  mprosamples <- read.table(str_c(pathMPro,'/samples.txt'),header = FALSE,sep = '\t',fill = TRUE,quote = "",
                           check.names = TRUE,stringsAsFactors = FALSE)
  
  
  if(colnames(MProData1)[1]=="Protein"){
    #总鉴定修饰蛋白
    allMProList <- MProData1$Accessions %>% unique()
    #该组可定量修饰蛋白 由于一个pro对应多个pep，故 上调+下调+不显著！=可定量
    quanMProList <- MProData2Dif$Accessions %>% unique()
    #上调
    difUpMPro <- MProData2Dif$Accessions[MProData2Dif[,ncolMPD2Dif]<0.05 & MProData2Dif[,ncolMPD2Dif-1]>FCMP] %>% unique()
    #下调
    difDownMPro <- MProData2Dif$Accessions[MProData2Dif[,ncolMPD2Dif]<0.05 & MProData2Dif[,ncolMPD2Dif-1]<(1/FCMP)] %>% unique()
    #不显著 
    noDiffMPro <- MProData2Dif$Accessions[MProData2Dif[,ncolMPD2Dif]>=0.05 | (MProData2Dif[,ncolMPD2Dif-1]<=FCMP & MProData2Dif[,ncolMPD2Dif-1]>=(1/FCMP))]  %>% unique()
  }else if(colnames(MProData1)[1]=="Sequence"){
    #总鉴定修饰蛋白
    allMProList <- unlist(lapply(MProData1$Protein.Group.Accessions,function(x){return(str_split(x,";")[[1]])})) %>% unique()
    #该组可定量修饰蛋白 由于一个pro对应多个pep，故 上调+下调+不显著！=可定量
    quanMProList <- unlist(lapply(MProData2Dif$Protein.Group.Accessions,function(x){return(str_split(x,";")[[1]])})) %>% unique()
    #上调
    difUpMPro <- unlist(lapply(MProData2Dif$Protein.Group.Accessions[MProData2Dif[,ncolMPD2Dif]<0.05 & MProData2Dif[,ncolMPD2Dif-1]>FCMP],
                               function(x){return(str_split(x,";")[[1]])})) %>% unique()
    #下调
    difDownMPro <- unlist(lapply(MProData2Dif$Protein.Group.Accessions[MProData2Dif[,ncolMPD2Dif]<0.05 & MProData2Dif[,ncolMPD2Dif-1]<(1/FCMP)],
                                 function(x){return(str_split(x,";")[[1]])})) %>% unique()
    #不显著 
    noDiffMPro <- unlist(lapply(MProData2Dif$Protein.Group.Accessions[MProData2Dif[,ncolMPD2Dif]>=0.05 | (MProData2Dif[,ncolMPD2Dif-1]<=FCMP & MProData2Dif[,ncolMPD2Dif-1]>=(1/FCMP))],
                                function(x){return(str_split(x,";")[[1]])})) %>% unique()
  }
  #红有#绿无
  if(str_c(groupCon,"有无差异分析") %in% getSheetNames(str_c(pathMPro,"/质谱鉴定和定量结果/附件2_修饰肽段显著性差异分析列表.xlsx"))){
    MProData2Exi <- read.xlsx(str_c(pathMPro,"/质谱鉴定和定量结果/附件2_修饰肽段显著性差异分析列表.xlsx"),
                              sheet=str_c(groupCon,"有无差异分析"),check.names = F)
    
    if(TRUE %in% grepl("intensity.",colnames(MProData2Exi), ignore.case = TRUE)){
      tmp <- MProData2Exi[,paste0("Intensity.",mprosamples[which(mprosamples[,3] == str_split(groupCon,"_vs_")[[1]][1]),2])] %>% 
                           apply(1,function(x){sum(is.na(x))==length(x)})
    }else{
      tmp <- MProData2Exi[,mprosamples[which(mprosamples[,3] == str_split(groupCon,"_vs_")[[1]]),2]]  %>% apply(1,function(x){sum(is.na(x))==length(x)})
    }
    #红有
    difExiMPro <- MProData2Exi$Protein[!tmp] %>% unique()
    #绿无
    difIneMPro <- MProData2Exi$Protein[tmp] %>% unique()
    
  }else{
    #红有
    difExiMPro <- c()
    #绿无
    difIneMPro <- c()
  }
  
  
  #Correlated proteins-Differential expressed only in phosphorylated protein level----
  onlyMPList <- intersect(c(difUpMPro,difDownMPro,difExiMPro,difIneMPro),noDiffPro) %>% unique()
  if(length(onlyMPList)>0){
    write.table(onlyMPList,str_c(groupCon,"/onlyMP/diff_list.txt"),quote = F,col.names = F,row.names = F)
  }else{
    unlink(str_c(groupCon,"/onlyMP"),recursive = T,force = T)
  }
  
  #Correlated proteins-Differential expressed both in protein and phosphorylated protein level----
  bothPMPList <- intersect(c(difUpPro,difDownPro,difExiPro,difInePro),c(difUpMPro,difDownMPro,difExiMPro,difIneMPro)) %>% unique()
  if(length(bothPMPList)>0){
    write.table(bothPMPList,str_c(groupCon,"/bothPMP/diff_list.txt"),quote = F,col.names = F,row.names = F)
  }else{
    unlink(str_c(groupCon,"/bothPMP"),recursive = T,force = T)
  }

}
proalllist <- read.table(str_c(pathPro,'/all_list.txt'),header = FALSE,sep = '\t',fill = TRUE,quote = "",
                         check.names = TRUE,stringsAsFactors = FALSE)
mproalllist<- read.table(str_c(pathMPro,'/all_list.txt'),header = FALSE,sep = '\t',fill = TRUE,quote = "",
                         check.names = TRUE,stringsAsFactors = FALSE)
alllist <- intersect(proalllist$V1, mproalllist$V1)%>% unique()
write.table(alllist,str_c(path,"/all_list.txt"),quote = F,col.names = F,row.names = F) 

