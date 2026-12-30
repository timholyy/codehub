library(stringr)
library(dplyr)
library(plyr)
library(ggplot2)
library(ggpubr)
library(openxlsx)
library(VennDiagram)
library(pathview)
library(pheatmap)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(showtext)
#library(org.Rn.eg.db)


#脚本参数
#windowsFonts( TNR=windowsFont("Times New Roman"),
#              WRYH=windowsFont("微软雅黑"))

#font_add("TNR","times.ttf")
#font_add("WRYH","MSYH.TTC")
#showtext_auto()
font_add("TNR",regular='/database/wzhang/Omics/font/TimesNewRoman.ttf')
font_add("WRYH",regular='/database/wzhang/Omics/font/msyh.ttf')
showtext_auto()

ppiPyPath <- "/database/proteome/Statistics/Pro_Propho/ppi.py"
waitingtime <- 300 #秒

#********************************************************
KSPath <- "/database/proteome/Statistics/Pro_Propho/Kinase_Substrate_Dataset"

arg <- commandArgs(T)
pathPro <- arg[1]
pathMPro <- arg[2]

FCP <- as.numeric(arg[3])
FCMP <- as.numeric(arg[4])

ppiSpecies <- arg[5]
path <- arg[6]
#path = "D:\\个性化\\联合分析\\YAS202011137945"
setwd(path)

groupvs <- read.table("groupvs.txt",header = F,sep = "\t",stringsAsFactors = F)
groupvs <- groupvs$V1

#自定义函数们####
#列表转数据框——列表元素长度不同
trans2df <- function(x){
  #x may should be a list containing multi-elements with unequal length
  maxlength <- max(sapply(x,length))
  df <- matrix(data = NA,ncol = length(x),nrow = maxlength)
  colnames(df) <- names(x)
  for(i in 1:length(x)){
    ifelse(length(x[[i]])==0,df[,i] <- NA,df[1:length(x[[i]]),i] <- x[[i]])
  }
  return(df)
}
#截断或换行过长字符
cutChar <- function(char,num,method="newline"){
  #char: sentence; num: how many words need (on one line),(eg.num=c(2,3,4))
  sentence <- str_to_sentence(char)
  wordNum <- str_split(sentence,"\\s")[[1]] %>% length()
  if(method=="cut"){
    newSentence <- str_c(word(sentence,1:num[1]),collapse = " ") %>%str_c("...")
    return(newSentence)
  }else if(method=="newline"){
    #写入的gap不匹配的处理，如共5词，c(1,2,3)=>c(1,2,2,);c(1,2,1)=>c(1,2,1,1)
    if(sum(num) < wordNum){
      num <- c(num,wordNum-sum(num))
    }else if(sum(num) > wordNum){
      num <- num[-length(num)]
      num <- c(num,wordNum-sum(num))
    }
    print(num)
    newSentenceTmp <- str_c(str_c(word(sentence,1:num[1]),collapse = " "),"\n")
    
    for(i in 2:length(num)){
      cum <- sum(num[(1:i)-1])
      newSentenceTmp <- str_c(newSentenceTmp,str_c(word(sentence,(cum+1):(cum+num[i])),collapse = " "),"\n")
    }
    newSentence <- str_sub(newSentenceTmp,1,nchar(newSentenceTmp)-2)
    # if(wordNum%%2 == 0) newSentence <- str_sub(newSentenceTmp,1,nchar(newSentenceTmp)-2)
    # else newSentence <- str_c(newSentenceTmp,word(sentence,(wordNum - wordNum %% num + 1):wordNum))
    return(newSentence)
  }
}
#输出表格样式####
sty_header<-createStyle(fontSize = 11,halign='center',valign='center',textDecoration='bold',wrapText=F)
sty_header2<-createStyle(fontSize = 11,halign='center',valign='center',textDecoration='bold',wrapText=T)
sty_highlight0 <- createStyle(fgFill = "#E1FFFF",border="TopBottomLeftRight",borderColour="grey")#淡青
sty_highlight1 <- createStyle(fgFill = "#F08080",border="TopBottomLeftRight",borderColour="grey")#浅红
sty_highlight2 <- createStyle(fgFill = "#DDA0DD",border="TopBottomLeftRight",borderColour="grey")#浅紫
sty_highlight3 <- createStyle(fgFill = "#FFFF00",border="TopBottomLeftRight",borderColour="grey")#浅黄
sty_highlight4 <- createStyle(fgFill = "#87CEEB",border="TopBottomLeftRight",borderColour="grey")#浅蓝
#文件结构----
dir.create("Statistics",recursive = T)
DirStructure <- function(groupCon){
  dir.create(str_c(groupCon,"/GO"),recursive = T)
  dir.create(str_c(groupCon,"/KEGG/map"),recursive = T)
  # dir.create(str_c(groupCon,"/Kinase"),recursive = T)
  dir.create(str_c(groupCon,"/PPI"),recursive = T)
}


# dir.create(str_c(groupCon,"/2功能分析/2.2KEGG通路分析/map"),recursive = T)
# dir.create(str_c(groupCon,"/2功能分析/2.3互作网络分析"),recursive = T)



# +=—__main__-=+  开始程序主体====
#
# 表1----
wb_table1 <- createWorkbook()
addWorksheet(wb_table1,sheetName = "ProteinStatis",tabColour = "#4682B4")
#设置内容表头，字符太长故用向量形式
data_table1 <- c(NA,"Proteins",
                 "Differential expressed proteins",
                 "modifiedproteins",
                 "Differential expressed modifiedproteins",
                 "Correlated proteins",
                 "Correlated proteins(Differential expressed only in protein level)",
                 "Correlated proteins(Differential expressed only in modifiedprotein level)",
                 "Correlated proteins(Differential expressed both in protein and modifiedprotein level)")
# 表2 ----
wb_table2 <- createWorkbook()
addWorksheet(wb_table2,sheetName = "DifferentialStatis",tabColour = "#4682B4")
#合并单元格，表示比较组分类
for(groupIndex in 1:length(groupvs)){
  mergeCells(wb_table2,sheet = "DifferentialStatis",cols = 2:4+3*(groupIndex-1),rows = 1)
}
#设置内容布局,行号固定，列号按公式2:4+3*(groupIndex-1)后延，即每个比较组3列
groupvs2 <- rep(groupvs[1], 3)
for (j in 2:length(groupvs)){
 groupvs2 <- c(groupvs2, rep(groupvs[j], 3))
}
data_table2 <- rbind(c("Comparisons",groupvs2),
                     c(NA,rep(c("Unchanged (Proteins)","Upregulated (Proteins)","Downregulated (Proteins)"),length(groupvs))))
data_table2 <- as.data.frame(data_table2,stringsAsFactors=F)
data_table2[3:5,1] <- c("Unchanged (Modifiedproteins)","Upregulated (Modifiedproteins)","Downregulated (Modifiedproteins)")


# 按比较组循环----
# 按比较组循环----
for(groupIndex in 1:length(groupvs)){
  groupCon <- groupvs[groupIndex]
  print(groupCon)
  DirStructure(groupCon)
  # Data Cleaning
  # 蛋白数据----------------------------------------------------------------
  proData1 <- read.xlsx(str_c(pathPro,"/Result/Schema/3_1_1_IdentifiedStatistics/List1_Proteins.xlsx"),
                        sheet=1,check.names = F)
  proData3Dif <- read.xlsx(str_c(pathPro,"/Result/Schema/3_2_1_DiffExpressedStatistics/List3_DifferentiallyExpressedProteins.xlsx"),
                           sheet=str_c(groupCon,"显著性差异分析"),check.names = F)
  ncolPD3Dif <- ncol(proData3Dif)
  prosamples <- read.table(str_c(pathPro,'/samples.txt'),header = FALSE,sep = '\t',fill = TRUE,quote = "",
                           check.names = TRUE,stringsAsFactors = FALSE)
  
  #nSamples <- length(grep('intensity',colnames(proData3Exi),ignore.case = T)) #默认相同重复数
  nSamples <- grep(str_c(str_split(groupCon,"_vs_")[[1]][1],"-\\d+"),colnames(proData3Dif),ignore.case = T) %>% length()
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
    noDiffPro <- proData3Dif$Protein[proData3Dif[,ncolPD3Dif]>=0.05 | (proData3Dif[,ncolPD3Dif-1]<=FCP & proData3Dif[,ncolPD3Dif-1]>=0.5)]  %>% unique()
    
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
  if(str_c(groupCon,"有无差异分析") %in% getSheetNames(str_c(pathPro,"/Result/Schema/3_2_1_DiffExpressedStatistics/List3_DifferentiallyExpressedProteins.xlsx"))){
    proData3Exi <- read.xlsx(str_c(pathPro,"/Result/Schema/3_2_1_DiffExpressedStatistics/List3_DifferentiallyExpressedProteins.xlsx"),
                             sheet=str_c(groupCon,"有无差异分析"),check.names = F)
    if(TRUE %in% grepl("LFQ.intensity.",colnames(proData3Exi))){
      tmp <- proData3Exi[,paste0("LFQ.intensity.",prosamples[which(prosamples[,3] == str_split(groupCon,"_vs_")[[1]][1]),2])] %>% apply(1,function(x){sum(is.na(x))==length(x)})
    }else{
      tmp <- proData3Exi[,prosamples[which(prosamples[,3] == str_split(groupCon,"_vs_")[[1]][1]),2]]  %>% apply(1,function(x){sum(is.na(x))==length(x)})
    }
    #红有
    difExiPro <- proData3Exi$Protein[!tmp]
    #绿无
    difInePro <- proData3Exi$Protein[tmp]
    quanProList <- c(quanProList, proData3Exi[,1])
  }else{
    #红有
    difExiPro <- c()
    #绿无
    difInePro <- c()
  }
  
  
  
  #
  # 修饰数据---------------------------------------------------------------
  MProData1 <- read.xlsx(str_c(pathMPro,"/质谱鉴定和定量结果/附件1_修饰肽段鉴定列表.xlsx"),
                         sheet=1,check.names = F)
  MProData2Dif <- read.xlsx(str_c(pathMPro,"/质谱鉴定和定量结果/附件2_修饰肽段显著性差异分析列表.xlsx"),
                            sheet=str_c(groupCon,"显著性差异分析"),check.names = F)
  ncolMPD2Dif <- ncol(MProData2Dif)
  mprosamples <- read.table(str_c(pathMPro,'/samples.txt'),header = FALSE,sep = '\t',fill = TRUE,quote = "",
                            check.names = TRUE,stringsAsFactors = FALSE)
  
  if(colnames(MProData1)[1]=="Protein"){
    #总鉴定修饰蛋白
    allMProList <- MProData1$Protein
    #该组可定量修饰蛋白 由于一个pro对应多个pep，故 上调+下调+不显著！=可定量
    quanMProList <- MProData2Dif$Protein
    #上调
    difUpMPro <- MProData2Dif$Protein[MProData2Dif[,ncolMPD2Dif]<0.05 & MProData2Dif[,ncolMPD2Dif-1]>FCMP] %>% unique()
    #下调
    difDownMPro <- MProData2Dif$Protein[MProData2Dif[,ncolMPD2Dif]<0.05 & MProData2Dif[,ncolMPD2Dif-1]<(1/FCMP)] %>% unique()
    #不显著 
    noDiffMPro <- MProData2Dif$Protein[MProData2Dif[,ncolMPD2Dif]>=0.05 | (MProData2Dif[,ncolMPD2Dif-1]<=FCMP & MProData2Dif[,ncolMPD2Dif-1]>=(1/FCMP))]  %>% unique()
  }else if(colnames(MProData1)[1]=="Accession"){
    #总鉴定修饰蛋白
    allMProList <- MProData1$Protein.Group.Accessions
    #该组可定量修饰蛋白 由于一个pro对应多个pep，故 上调+下调+不显著！=可定量
    quanMProList <- MProData2Dif$Accessions
    #上调
    difUpMPro <- MProData2Dif$Accessions[MProData2Dif[,ncolMPD2Dif]<0.05 & MProData2Dif[,ncolMPD2Dif-1]>FCMP] %>% unique()
    #下调
    difDownMPro <- MProData2Dif$Accessions[MProData2Dif[,ncolMPD2Dif]<0.05 & MProData2Dif[,ncolMPD2Dif-1]<(1/FCMP)] %>% unique()
    #不显著 
    noDiffMPro <- MProData2Dif$Accessions[MProData2Dif[,ncolMPD2Dif]>=0.05 | (MProData2Dif[,ncolMPD2Dif-1]<=FCMP & MProData2Dif[,ncolMPD2Dif-1]>=(1/FCMP))]  %>% unique()
  }else{
    #总鉴定修饰蛋白
    allMProList <- unlist(lapply(MProData1$Protein.Group.Accessions,function(x){return(str_split(x,"; ")[[1]][1])}))
    #该组可定量修饰蛋白 由于一个pro对应多个pep，故 上调+下调+不显著！=可定量
    quanMProList <- unlist(lapply(MProData2Dif$Protein.Group.Accessions,function(x){return(str_split(x,"; ")[[1]][1])}))
    #上调
    difUpMPro <- unlist(lapply(MProData2Dif$Protein.Group.Accessions[MProData2Dif[,ncolMPD2Dif]<0.05 & MProData2Dif[,ncolMPD2Dif-1]>FCMP],
                               function(x){return(str_split(x,"; ")[[1]][1])})) %>% unique()
    #下调
    difDownMPro <- unlist(lapply(MProData2Dif$Protein.Group.Accessions[MProData2Dif[,ncolMPD2Dif]<0.05 & MProData2Dif[,ncolMPD2Dif-1]<(1/FCMP)],
                                 function(x){return(str_split(x,"; ")[[1]][1])})) %>% unique()
    #不显著 
    noDiffMPro <- unlist(lapply(MProData2Dif$Protein.Group.Accessions[MProData2Dif[,ncolMPD2Dif]>=0.05 | (MProData2Dif[,ncolMPD2Dif-1]<=FCMP & MProData2Dif[,ncolMPD2Dif-1]>=(1/FCMP))],
                                function(x){return(str_split(x,"; ")[[1]][1])})) %>% unique()
  }
  #红有#绿无
  if(str_c(groupCon,"有无差异分析") %in% getSheetNames(str_c(pathMPro,"/质谱鉴定和定量结果/附件2_修饰肽段显著性差异分析列表.xlsx"))){
    MProData2Exi <- read.xlsx(str_c(pathMPro,"/质谱鉴定和定量结果/附件2_修饰肽段显著性差异分析列表.xlsx"),
                              sheet=str_c(groupCon,"有无差异分析"),check.names = F)
    if(TRUE %in% grepl("intensity.",colnames(MProData2Exi), ignore.case = TRUE)){
      tmp <- MProData2Exi[,paste0("Intensity.",mprosamples[which(mprosamples[,3] == str_split(groupCon,"_vs_")[[1]][1]),2])] %>% 
        apply(1,function(x){sum(is.na(x))==length(x)})
    }else{
      tmp <- MProData2Exi[,mprosamples[which(mprosamples[,3] == str_split(groupCon,"_vs_")[[1]][1]),2]]  %>% apply(1,function(x){sum(is.na(x))==length(x)})
    }
    #红有
    difExiMPro <- MProData2Exi$Protein[!tmp] %>% unique()
    #绿无
    difIneMPro <- MProData2Exi$Protein[tmp] %>% unique()
    quanMProList <- c(quanMProList, MProData2Exi[,1])
  }else{
    #红有
    difExiMPro <- c()
    #绿无
    difIneMPro <- c()
  }
  noDiffMPro <- setdiff(noDiffMPro, c(difUpMPro, difDownMPro, difExiMPro, difIneMPro) %>% unique())
  
  
  # proteinINFO 整理蛋白信息----
  if(colnames(MProData1)[1]=="Protein" | colnames(MProData1)[1]=="Accession"){
    if("Protein.Name" %in% colnames(proData1))
      proINFO <- data.frame("Protein ID" = c(allProList,allMProList),
                            "Protein Name" = c(proData1$Protein.Name,MProData1$Protein.Name),
                            "Gene Name" = c(proData1$Gene.Name,MProData1$Gene.Name),
                            stringsAsFactors = F,check.names = F) %>% unique()
    else
      proINFO <- data.frame("Protein ID" = c(allProList,allMProList),
                            "Protein Name" = c(rep(NA,length(allProList)),rep(NA,length(allMProList))),
                            "Gene Name" = c(rep(NA,length(allProList)),rep(NA,length(allMProList))),
                            stringsAsFactors = F,check.names = F) %>% unique()
  }else{
    if("Protein.Name" %in% colnames(proData1)){
      MproData1.get.info <- data.frame(pn = unlist(lapply(MProData1$Protein.Names,function(x){return(str_split(x,";")[[1]][1])})),
                                       gn = unlist(lapply(MProData1$Gene.Names, function(x){return(str_split(x,";")[[1]][1])})),stringsAsFactors = FALSE)
      proINFO <- data.frame("Protein ID" = c(allProList,allMProList),
                            "Protein Name" = c(proData1$Protein.Name,MproData1.get.info[,1]),
                            "Gene Name" = c(proData1$Gene.Name,MproData1.get.info[,2]),
                            stringsAsFactors = F,check.names = F) %>% unique()
    }else{
      proINFO <- data.frame("Protein ID" = c(allProList,allMProList),
                            "Protein Name" = c(rep(NA,length(allProList)),rep(NA,length(allMProList))),
                            "Gene Name" = c(rep(NA,length(allProList)),rep(NA,length(allMProList))),
                            stringsAsFactors = F,check.names = F) %>% unique()
    }
  }
  
  if(duplicated(proINFO$`Protein ID`) %>% sum() != 0){
    proINFO <- proINFO[-which(duplicated(proINFO$`Protein ID`)),]
  }
  
  
  
  
  # 每组差异表达 Venn----
  proteinsVenn <- list()
  proteinsVenn[["Proteins"]] <- quanProList %>% unique()
  proteinsVenn[["modifiedproteins"]] <- quanMProList %>% unique()
  proteinsVenn[["Differential Expressed Proteins"]] <- c(difUpPro,difDownPro,difExiPro,difInePro) %>% unique()
  proteinsVenn[["Differential Expressed modifiedproteins"]] <- c(difUpMPro,difDownMPro,difExiMPro,difIneMPro) %>% unique()
  resultout <- get.venn.partitions(proteinsVenn,force.unique = TRUE)
  total.num <- ifelse(length(quanProList)>length(quanMProList),length(quanProList),length(quanMProList))
  result <- data.frame("Proteins" = c(quanProList, rep(NA,total.num-length(quanProList))),
                       "modifiedproteins" = c(proteinsVenn[["modifiedproteins"]], rep(NA,total.num-length(proteinsVenn[["modifiedproteins"]]))),
                       "Differential Expressed Proteins"=c(proteinsVenn[["Differential Expressed Proteins"]], rep(NA,total.num-length(proteinsVenn[["Differential Expressed Proteins"]]))),
                       "Differential Expressed modifiedproteins"=c(proteinsVenn[["Differential Expressed modifiedproteins"]],rep(NA,total.num-length(proteinsVenn[["Differential Expressed modifiedproteins"]]))),
                       stringsAsFactors = FALSE, check.names = FALSE)
  outname <- colnames(result)
  for (i in 1:nrow(resultout)) {
    d <- na.omit(resultout[i,"..values.."][[1]])
    ou <- ifelse(sum(as.vector(resultout[i,1:4]==TRUE))==4,'overlap','uniq')
    outname <- c(outname,paste0(paste(colnames(resultout)[which(resultout[i,1:4]==TRUE)],collapse = '_'),"_",ou))
    d <- c(d,rep(NA,total.num-length(d)))
    result <- data.frame(result,d,stringsAsFactors = FALSE, check.names = FALSE)
  }
  names(result) <- outname
  write.table(result,file=str_c(groupCon,"/Venn.csv"),sep=",",na=" ",row.names = FALSE, col.names = TRUE)

  color_v <- c("dodgerblue", "goldenrod1", "darkorange1", "seagreen3", "orchid3")

  venn <- venn.diagram(proteinsVenn,category.names=names(proteinsVenn),
                       col = color_v[1:length(proteinsVenn)],fill = color_v[1:length(proteinsVenn)],
                       margin=c(0.15,0.15,0.15,0.15),lwd=1,lty=1,cat.cex=0.8,cex=0.8,sub.fontfamily="TNR",
                       filename=NULL)
  font_add('SimSun',regular='/database/wzhang/Omics/font/simsun.ttc')
  png(filename = str_c(groupCon,"/Venn.png"), width = 20,height = 18,units ="cm",bg="white",res=300,family = "WRYH")
  grid.draw(venn)
  dev.off()
  pdf(file = str_c(groupCon,"/Venn.pdf"),family = "GB1")
  grid.draw(venn)
  dev.off()

  # 每组差异表达 Volcano ----
  pro.hsa.no <- length(difExiPro) + length(difInePro)
  if(pro.hsa.no == 0){
    quanProList.remove <- quanProList
  }else{
    quanProList.remove <- quanProList[-c((length(quanProList) - pro.hsa.no +1):length(quanProList))]
  }
  mpro.hsa.no <- length(difExiMPro) + length(difIneMPro)
  if(mpro.hsa.no == 0){
    quanMProList.remove <- quanMProList
  }else{
    quanMProList.remove <- quanMProList[-c((length(quanMProList) - nrow(MProData2Exi) +1):length(quanMProList))]
  }
  proteinsVolcano <- data.frame(pro=c(quanProList.remove,quanMProList.remove),
                                FC=c(proData3Dif[,ncol(proData3Dif)-1],MProData2Dif[,ncol(MProData2Dif)-1]),
                                P=c(proData3Dif[,ncol(proData3Dif)],MProData2Dif[,ncol(MProData2Dif)]),
                                type=c(rep("only in protein level",nrow(proData3Dif)),
                                       rep("only in modifiedprotein level",nrow(MProData2Dif))),
                                col=c(rep("only in protein level",nrow(proData3Dif)),
                                      rep("only in modifiedprotein level",nrow(MProData2Dif))),
                                stringsAsFactors = F)
  proteinsVolcano$col[proteinsVolcano$pro %in% intersect(c(difUpPro,difDownPro),c(difUpMPro,difDownMPro))&proteinsVolcano$type == "only in protein level"] <- "both in protein and modifiedprotein level"
  proteinsVolcano$col[proteinsVolcano$pro %in% intersect(c(difUpPro,difDownPro),c(difUpMPro,difDownMPro))&proteinsVolcano$type == "only in modifiedprotein level"&(proteinsVolcano$FC>FCMP|proteinsVolcano$FC<(1/FCMP))&proteinsVolcano$P<0.05] <- "both in protein and modifiedprotein level"
  
  proteinsVolcano$col[(proteinsVolcano$P>=0.05 | (proteinsVolcano$FC>=(1/FCP) & proteinsVolcano$FC<=FCP))&proteinsVolcano$type == "only in protein level"] <- "No significant change"
  proteinsVolcano$col[(proteinsVolcano$P>=0.05 | (proteinsVolcano$FC>=(1/FCMP) & proteinsVolcano$FC<=FCMP))&proteinsVolcano$type == "only in modifiedprotein level"] <- "No significant change"
  
  proteinsVolcano$FC[which(proteinsVolcano$FC > 2^5)] <- 2^5
  proteinsVolcano$FC[which(proteinsVolcano$FC < 2^-5)] <- 2^-5
  proteinsVolcano$P[which(proteinsVolcano$P < 1e-15)] <- 1e-15
  proteinsVolcano <- unique(proteinsVolcano)
  write.table(proteinsVolcano,file = str_c(groupCon,"/Volcano.csv"),sep=",",na=" ",row.names = FALSE, col.names = TRUE)

  pVol <- ggplot(proteinsVolcano,aes(x=log2(FC),y=-log10(P)))+
    geom_point(aes(color=factor(col,levels = c("No significant change",
                                               "only in modifiedprotein level",
                                               "only in protein level",
                                               "both in protein and modifiedprotein level"))),
               alpha = 0.4,size=2.5,shape=19)+
    scale_color_manual(NULL,values = c("#696969","#FFA500","#00BFFF","#000080"))+
    geom_hline(yintercept=-log10(0.05),linetype=2,color="#808080",size=0.8)+
    geom_vline(xintercept=c(log2(1/FCP),log2(FCP)),linetype=2,color="#808080",size=0.8)+
    labs()+
    scale_x_continuous(limits = c(-5,5),breaks = seq(-5,5,1))+
    scale_y_continuous(expand = c(0,.05),limits = c(0,ceiling(max(-log10(proteinsVolcano$P)))),
                       breaks = seq(0,ceiling(max(-log10(proteinsVolcano$P))),1))+
    theme(legend.position = c(0.8,0.9),legend.background = element_blank(),legend.box.margin = margin(-4,2,2,2,unit = "pt"),
          legend.box = "vertical",legend.box.background = element_rect(colour = "#696969",size = 0.5),
          legend.key = element_blank(),legend.key.height = unit(.35,units = "cm"),legend.key.width=unit(.1,units = "cm"),
          legend.title = element_blank(),legend.text = element_text(family = "TNR",size = 20),
          axis.title.y = element_text(family = "TNR",size=30),
          axis.title.x = element_text(family = "TNR",size=30),
          axis.text.x = element_text(family = "TNR",size = 25,hjust = 1),
          axis.text.y = element_text(family = "TNR",size = 25,hjust = 1),
          axis.ticks.x = element_line(size = 1),axis.line.x = element_line(size = 0.6,colour = "black",lineend = "round"),
          axis.ticks.y = element_line(size = 1),axis.line.y = element_line(size = 0.6,colour = "black",lineend = "round"),
          panel.background = element_rect(fill = "white"))
  font_add("TNR",regular='/database/wzhang/Omics/font/TimesNewRoman.ttf')
  ggsave(str_c(groupCon,"/Volcano.png"),pVol,width = 18,height = 18,units ="cm",dpi=300)
  font_add("TNR",regular='/database/wzhang/Omics/font/TimesNewRoman.ttf')
  ggsave(str_c(groupCon,"/Volcano.pdf"),pVol,width = 15,height = 15)
   #pdf(file = str_c(groupCon,"/Volcano_Protein.pdf"),width = 15,height = 15)
   #pVol
   #dev.off()


  # 每组差异表达 FC-Cluster ----
  cluProList <- intersect(quanProList.remove,quanMProList.remove)
  cluP <- proData3Dif[which(quanProList.remove %in% cluProList),c(1,ncol(proData3Dif)-1)]
  if(colnames(MProData1)[1]=="Sequence"){
    cluMP <- MProData2Dif[which(unlist(lapply(MProData2Dif$Protein.Group.Accessions, function(x){return(str_split(x,"; ")[[1]][1])})) %in% cluProList),
                          c("Protein.Group.Accessions","Sequence","Modifications",colnames(MProData2Dif)[ncol(MProData2Dif)-1])]
    cluMP[,1] <- lapply(cluMP[,1], function(x){return(str_split(x,"; ")[[1]][1])}) %>% unlist()
    colnames(cluMP)[1] <- "Protein"
  }else{
    cluMP <- MProData2Dif[which(MProData2Dif$Protein %in% cluProList),c(which(colnames(MProData2Dif)=="Protein"),
                                                                        which(colnames(MProData2Dif)=="Modified.peptide"),
                                                                        which(colnames(MProData2Dif)=="PTMLocation"),
                                                                        ncol(MProData2Dif)-1)]
    #cluMP$Sequence.window <- str_remove(cluMP$Sequence.window,";.*")
  }
  #cluPMP <- merge(cluP,cluMP,by="Protein",suffixes=c(".P",".MP"))
  if(colnames(cluP)[1]=="Accession"){
    cluPMP <- inner_join(cluP,cluMP,by=c("Accession"="Protein"),suffixes=c(".P",".MP"))
  }else{
    #cluPMP <- inner_join(cluP,cluMP,by=c("Protein"="Protein"),suffixes=c(".P",".MP"))
    cluPMP <- merge(cluP,cluMP,by="Protein",suffixes=c(".P",".MP"))
  }
  if(colnames(MProData1)[1]=="Sequence"){
    rownames(cluPMP) <- str_c(cluPMP[,1],":",cluPMP$Sequence,":",cluPMP$Modifications)
    clu <- cluPMP[,c(2,5)] %>% log2()
    cluPMP <- cluPMP[,c(1,3,4,2,5)]
  }else{
    rownames(cluPMP) <- paste0(rownames(cluPMP),cluPMP[,1],":",cluPMP$Modified.peptide, ":", cluPMP$PTMLocation)
    clu <- cluPMP[,c(2,5)] %>% log2()
    cluPMP <- cluPMP[,c(1,3,4,2,5)]
  }
  

  if(nrow(clu)!=0){
    #方便绘图修改绘图范围+-2，可以更改
    clu[,1] <- lapply(clu[,1],function(x){
      if(x>2){x <- 2}
      else if(x< -2){x <- -2 }
      else{x}
    }) %>% unlist()
    clu[,2] <- lapply(clu[,2],function(x){
      if(x>2) x <- 2
      else if(x< -2) x <- -2
      else x
    }) %>% unlist()



    pheatmap(clu,cluster_cols = F,labels_col=c("Proteome","Modified Proteome"),
             show_rownames = F,show_colnames = T,angle_col = 45,width = 4,
             filename=str_c(groupCon,"/FCcluster.png"))
    pheatmap(clu,cluster_cols = F,labels_col=c("Proteome","Modified Proteome"),
             show_rownames = F,show_colnames = T,angle_col = 45,width = 3,
             filename=str_c(groupCon,"/FCcluster.pdf"))
    pheatmap(clu,cluster_cols = F,labels_col=c("Proteome","Modified Proteome"),
             show_rownames = T,fontsize_row=3*ifelse(nrow(clu)>=4000,6000/nrow(clu),1),cellheight = 3 * ifelse(nrow(clu)>=4000,6000/nrow(clu),1),
             show_colnames = T,angle_col = 45,#width = 3,
             filename=str_c(groupCon,"/FCcluster_detail.png"))
    pheatmap(clu,cluster_cols = F,labels_col=c("Proteome","Modified Proteome"),
             show_rownames = T,fontsize_row=1.5*ifelse(nrow(clu)>=4000,8000/nrow(clu),1),cellheight = 1.5*ifelse(nrow(clu)>=4000,8000/nrow(clu),1),
             show_colnames = T,angle_col = 45,#width = 3,
             filename=str_c(groupCon,"/FCcluster_detail.pdf"))

    wb <- createWorkbook()
    addWorksheet(wb,"Clust")
    setColWidths(wb,"Clust",cols = c(1:4),widths = "auto")
    writeData(wb,"Clust",cluPMP,headerStyle = sty_header2,rowNames = F)
    saveWorkbook(wb,str_c(groupCon,"/Cluster.xlsx"),overwrite = T)
  }

  
  
  # 表1----
  getInterNum <- function(x,y){intersect(x,y) %>% unique() %>% length()}
  #可定量，差异表达，
  data_table1_tmp <- c(groupCon,
                       quanProList %>% unique() %>% length(),
                       c(difUpPro,difDownPro,difExiPro,difInePro) %>% unique() %>% length(),
                       quanMProList %>% unique() %>% length(),
                       c(difUpMPro,difDownMPro,difExiMPro,difIneMPro) %>% unique() %>% length(),
                       getInterNum(quanProList,quanMProList),
                       getInterNum(c(difUpPro,difDownPro,difExiPro,difInePro),noDiffMPro),
                       getInterNum(c(difUpMPro,difDownMPro,difExiMPro,difIneMPro),noDiffPro),
                       getInterNum(c(difUpPro,difDownPro,difExiPro,difInePro),c(difUpMPro,difDownMPro,difExiMPro,difIneMPro)))
  data_table1 <- rbind(data_table1,data_table1_tmp)
  data_table1 <- unique(data_table1)
  # 统计图：hist+Venn
  # 每组差异表达 histogram----
  data_table1_plot_groupCon <- data.frame(group=rep(data_table1_tmp[1],3),
                                          number=data_table1_tmp[7:9] %>% as.vector() %>% as.numeric(),
                                          classify=data_table1[1,7:9] %>% str_extract("(?<=\\().*(?=\\))"),
                                          stringsAsFactors = F)
  data_table1_plot_groupCon$classify <- lapply(data_table1_plot_groupCon$classify,cutChar,c(2,2)) %>% unlist()
  topLim <- ceiling(max(data_table1_plot_groupCon$number)/50)*50+25 #扩大边框

  pDiffCorrCon <- ggplot(data_table1_plot_groupCon,aes(x=classify,y=number,fill=c(brewer.pal(3,"Set1"))))+
    geom_bar(stat = 'identity',position = 'dodge',width = .75)+
    labs(y="Number of Protein")+coord_flip()+
    scale_y_continuous(expand = c(0,0),limits = c(0,topLim),breaks = seq(0,topLim,50))+
    geom_text(aes(x=classify,y=number+topLim/25,label=number),angle=0,size=5)+#theme_bw()+
    theme(axis.title.x = element_text(family = "TNR",size=28,vjust = -1.5),
          axis.title.y = element_blank(),
          axis.text.x = element_text(angle = -90,family = "TNR",size = 20,hjust = 1),
          axis.text.y = element_text(angle = 0,family = "TNR",size = 20),
          axis.ticks.x = element_line(size = 1),axis.line.x = element_line(colour = "black",lineend = "round"),
          axis.ticks.y = element_line(size = 1),axis.line.y = element_line(colour = "black",lineend = "round"),
          axis.line.x.top = element_line(colour = "black",lineend = "round"),
          panel.background = element_rect(fill = "white",linetype =3),panel.border = element_rect(fill = NA,colour = "black"),
          panel.grid = element_line(colour = "grey",linetype = 3),
          plot.margin = margin(1,1,1,1,unit = "cm"))+
    guides(fill = F)
  font_add("TNR",regular='/database/wzhang/Omics/font/TimesNewRoman.ttf')
  ggsave(str_c(groupCon,"/StatisBarplot.png"),plot = pDiffCorrCon,device = "png",width = 14,height = 12,units ="cm",dpi=300)
  font_add("TNR",regular='/database/wzhang/Omics/font/TimesNewRoman.ttf')
  ggsave(str_c(groupCon,"/StatisBarplot.pdf"),plot = pDiffCorrCon,device = "pdf",width = 15,height = 10)
  
  # 表2 ----
  #每个比较组9个统计数据,【3:5行】*【2:4+3*(groupIndex-1)列】#Unchanged (Proteins)	Upregulated (Proteins)	Downregulated (Proteins)
  getInterNum <- function(x,y){intersect(x,y) %>% unique() %>% length()}
  data_table2[3,2:4+3*(groupIndex-1)] <- c(getInterNum(noDiffMPro,noDiffPro),getInterNum(noDiffMPro,difUpPro),getInterNum(noDiffMPro,difDownPro))
  data_table2[4,2:4+3*(groupIndex-1)] <- c(getInterNum(difUpMPro,noDiffPro),getInterNum(difUpMPro,difUpPro),getInterNum(difUpMPro,difDownPro))
  data_table2[5,2:4+3*(groupIndex-1)] <- c(getInterNum(difDownMPro,noDiffPro),getInterNum(difDownMPro,difUpPro),getInterNum(difDownMPro,difDownPro))
  # 
  # GO ----
  GOProBP <- read.xlsx(str_c(pathPro,"/Result/Schema/3_3_3_GO/",groupCon,"/GO.xlsx"),sheet = "BP") #包含level1
  GOProMF <- read.xlsx(str_c(pathPro,"/Result/Schema/3_3_3_GO/",groupCon,"/GO.xlsx"),sheet = "MF")
  GOProCC <- read.xlsx(str_c(pathPro,"/Result/Schema/3_3_3_GO/",groupCon,"/GO.xlsx"),sheet = "CC")
  GOProEnrich <- read.xlsx(str_c(pathPro,"/Result/Schema/3_3_3_GO/",groupCon,"/GO.xlsx"),sheet = "Enrichment")

  GOMProBP <- read.xlsx(str_c(pathMPro,"/",groupCon,"/go/GO.xlsx"),sheet = "BP")
  GOMProMF <- read.xlsx(str_c(pathMPro,"/",groupCon,"/go/GO.xlsx"),sheet = "MF")
  GOMProCC <- read.xlsx(str_c(pathMPro,"/",groupCon,"/go/GO.xlsx"),sheet = "CC")
  GOMProEnrich <- read.xlsx(str_c(pathMPro,"/",groupCon,"/go/GO.xlsx"),sheet = "Enrichment")

  if(dir.exists(str_c(groupCon,"/onlyMP"))){
    GOMProOnlyMP <- read.xlsx(str_c(groupCon,"/onlyMP/go/GO.xlsx"),sheet = "Enrichment")
  }else{
    GOMProOnlyMP <- NULL
  }
  if(dir.exists(str_c(groupCon,"/bothPMP"))){
    GOMProBothPMP <- read.xlsx(str_c(groupCon,"/bothPMP/go/GO.xlsx"),sheet = "Enrichment")
  }else{
    GOMProBothPMP <- NULL
  }

  # 两单组学对比GO Enrichment Bubble plot----
  colnames(GOProEnrich) <- colnames(GOMProEnrich)
  GOPMPEnrich <- merge(GOProEnrich,GOMProEnrich,by="GO_ID",all=T,suffixes=c(".P",".MP"))
  GOPMPEnrich <- filter(GOPMPEnrich,P.value.P<0.05 | P.value.MP<0.05)

  fn<-str_c(groupCon,"/GOPMPEnrich.xlsx")
  if (file.exists(fn)){file.remove(fn)}

  write.xlsx(GOPMPEnrich,str_c(groupCon,"/GOPMPEnrich.xlsx"))


  #write.xlsx(GOPMPEnrich,"GOPMPEnrich.xlsx")
  GOPMPEnrichDf <- data.frame(GOTerm=c(GOPMPEnrich$Term.P,GOPMPEnrich$Term.MP),
                              Num=c(GOPMPEnrich$Test.P,GOPMPEnrich$Test.MP),
                              Type=c(GOPMPEnrich$Category.P,GOPMPEnrich$Category.MP),
                              PValue=c(GOPMPEnrich$P.value.P,GOPMPEnrich$P.value.MP),
                              RichFactor=c(GOPMPEnrich$richFactor.P,GOPMPEnrich$richFactor.MP),
                              Data=rep(c("P","MP"),each=nrow(GOPMPEnrich)),
                              stringsAsFactors = F)
  GOPMPEnrichDf <- filter(GOPMPEnrichDf,!is.na(GOTerm) & PValue<0.05)
  #每项保留10个
  GOPMPEnrichDfTop10 <- c()
  for(t in c("C","F","P")){
    tmp <- GOPMPEnrichDf[GOPMPEnrichDf$Type==t,]
    tmp <- tmp[order(tmp$Num,decreasing = T),]
    if(sum(tmp$Data=="P")>=10){
      tmpP <- tmp[tmp$Data=="P",][1:10,]
    }else{
      tmpP <- tmp[tmp$Data=="P",]
    }
    if(sum(tmp$Data=="MP")>=10){
      tmpMP <- tmp[tmp$Data=="MP",][1:10,]
    }else{
      tmpMP <- tmp[tmp$Data=="MP",]
    }
    GOPMPEnrichDfTop10 <- rbind(GOPMPEnrichDfTop10,tmpP,tmpMP)
  }

  GOPMPEnrichDfTop10$Type <- str_replace_all(GOPMPEnrichDfTop10$Type,"C","Cellular Component")
  GOPMPEnrichDfTop10$Type <- str_replace_all(GOPMPEnrichDfTop10$Type,"F","Molecular Function")
  GOPMPEnrichDfTop10$Type <- str_replace_all(GOPMPEnrichDfTop10$Type,"P","Biological Process")

  pGO <- ggplot(GOPMPEnrichDfTop10,aes(x=RichFactor,y=GOTerm))+
    geom_point(aes(size=Num,color=-1*log10(PValue),shape=factor(Data,levels = c("P","MP")),alpha=0.8))+
    labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor")+
    scale_colour_gradient(low="#4682B4",high="#B22222")+
    scale_shape_discrete(name="Protien Number",labels=c("Proteome","Modified Proteome"))+
    guides(fill=F,alpha=F,shape=guide_legend(title=""))+
    facet_grid(Type~.,scales = "free", space = "free")+
    theme(axis.title.x = element_text(family = "TNR",size=30),
          axis.text.x = element_text(family = "TNR",size = 20),
          axis.text.y = element_text(family = "TNR",size = 20,angle = 0,hjust = 1),
          axis.title.y = element_text(family = "TNR",size=30),
          legend.title = element_text(family = "TNR",size = 20),
          legend.text = element_text(family = "TNR",size = 20),
          axis.line.x = element_line(colour = "black",lineend = "round"),
          axis.line.y = element_line(colour = "black",lineend = "round"),
          strip.text = element_text(family = "TNR",size=20),
          plot.margin = margin(1,1,1,1,unit = "cm"),
          panel.background = element_blank(),
          panel.border = element_rect(fill = NA,colour = "black",inherit.blank = T))

  ggsave(str_c(groupCon,"/GO/GO_Enrichment.png"),plot = pGO,device = "png",width = 25,height = 18,units ="cm",dpi=300)
  font_add("TNR",regular='/database/wzhang/Omics/font/TimesNewRoman.ttf')
  ggsave(str_c(groupCon,"/GO/GO_Enrichment.pdf"),plot = pGO,device = "pdf",width = 25,height = 18)

  # pdf(file = str_c(groupCon,"/GO/GO_Enrichment.pdf"),width = 18,height = 12)
  # pGO
  # dev.off()

  # P无差异 MP有差异（only MP）注释富集----
  # P有差异 MP有差异（both PMP）注释富集----

  # 表4 GO----

  data_table4_tmpall <- rbind(GOProBP,GOProMF,GOProCC,GOMProBP,GOMProMF,GOMProCC)
  data_table4_tmp <- data_table4_tmpall[,1:4] %>% unique()
  for(i in c("GOProEnrich","GOMProEnrich","GOMProOnlyMP","GOMProBothPMP")){
    tmp <- get(i)
    if(is.null(tmp)){
      data_table4_tmp <- cbind(data_table4_tmp,data.frame(matrix(NA,nrow(data_table4_tmp),3),stringsAsFactors = F))
    }else{
      tmp$Enrichment <- "NO"
      tmp$Enrichment[tmp$P.value<0.05] <- "YES"
      data_table4_tmp <- left_join(data_table4_tmp,tmp[,c(1,13,15,16)],by=c("GO_ID"="GO_ID"))
    }}

  data_table4 <- rbind(c("Level","GO_ID","Term","Type",
                         rep(c("Differential expressed protein","Differential expressed modified protein",
                               "Correlated proteins-Differential expressed only in modified protein level",
                               "Correlated proteins-Differential expressed both in protein and modified protein level"),each=3)),
                       c("Level","GO_ID","Term","Type",
                         rep(c("P value","richFactor","Enrichment"),4))) %>% as.data.frame(stringsAsFactors=F)
  colnames(data_table4_tmp) <- colnames(data_table4)
  data_table4 <- rbind(data_table4,data_table4_tmp)
  ##更新删除correlated 相关的列
  data_table4 <- data_table4[,1:(length(data_table4)-6)]
  wb_table4 <- createWorkbook()
  addWorksheet(wb_table4,sheetName = "GO",tabColour = "#4682B4")
  mergeCells(wb_table4,sheet = "GO",cols = 1,rows = 1:2)
  mergeCells(wb_table4,sheet = "GO",cols = 2,rows = 1:2)
  mergeCells(wb_table4,sheet = "GO",cols = 3,rows = 1:2)
  mergeCells(wb_table4,sheet = "GO",cols = 4,rows = 1:2)
  mergeCells(wb_table4,sheet = "GO",cols = 5:7,rows = 1)
  mergeCells(wb_table4,sheet = "GO",cols = 8:10,rows = 1)
  #mergeCells(wb_table4,sheet = "GO",cols = 11:13,rows = 1)
  #mergeCells(wb_table4,sheet = "GO",cols = 14:16,rows = 1)

  writeData(wb_table4,"GO",data_table4,colNames = F,rowNames = F )
  saveWorkbook(wb_table4,str_c(groupCon,"/GO/表4-GO功能富集详情表.xlsx"),overwrite = T)

  # KEGG ----

  KEGGProEnrich <- read.xlsx(str_c(pathPro,"/Result/Schema/3_3_4_KEGG/",groupCon,"/kegg.xlsx"),sheet = "Enrichment")
  if(colnames(KEGGProEnrich)[1] == "Level1")
    KEGGProEnrich <- KEGGProEnrich[,3:ncol(KEGGProEnrich)]
  KEGGMProEnrich <- read.xlsx(str_c(pathMPro,"/",groupCon,"/kegg/kegg.xlsx"),sheet = "Enrichment")
  if(colnames(KEGGMProEnrich)[1] == "Level1")
    KEGGMProEnrich <- KEGGMProEnrich[,3:ncol(KEGGMProEnrich)]

  if(dir.exists(str_c(groupCon,"/onlyMP"))&file.exists(str_c(groupCon,"/onlyMP/kegg/KEGG.xlsx"))){
    KEGGMProOnlyMP <- read.xlsx(str_c(groupCon,"/onlyMP/kegg/KEGG.xlsx"),sheet = "Enrichment")
  }else{
    KEGGMProOnlyMP <- NULL
  }
  if(dir.exists(str_c(groupCon,"/bothPMP"))&file.exists(str_c(groupCon,"/bothPMP/kegg/KEGG.xlsx"))){
    KEGGMProBothPMP <- read.xlsx(str_c(groupCon,"/bothPMP/kegg/KEGG.xlsx"),sheet = "Enrichment")
  }else{
    KEGGMProBothPMP <- NULL
  }

  data_table5_tmpall <- rbind(KEGGProEnrich,KEGGMProEnrich)
  data_table5_tmp <- data_table5_tmpall[,c("Map_ID","Map_Name")] %>% unique()
  for(i in c("KEGGProEnrich","KEGGMProEnrich","KEGGMProOnlyMP","KEGGMProBothPMP")){
    tmp <- get(i)
    if(is.null(tmp)){
      data_table5_tmp <- cbind(data_table5_tmp,data.frame(matrix(NA,nrow(data_table5_tmp),3),stringsAsFactors = F))
    }else if(nrow(tmp)==0){
      data_table5_tmp <- cbind(data_table5_tmp,data.frame(matrix(NA,nrow(data_table5_tmp),3),stringsAsFactors = F))
    }else{
      tmp$Enrichment <- "NO"
      tmp$Enrichment[tmp$P.value<0.05] <- "YES"
      data_table5_tmp <- left_join(data_table5_tmp,tmp[,c("Map_ID","P.value","richFactor","Enrichment")],by=c("Map_ID"="Map_ID"))
    }}

  # 两单组学对比KEGG Enrichment Bubble plot----
  KEGGPMPEnrich <- merge(KEGGProEnrich,KEGGMProEnrich,by="Map_ID",all=T,suffixes=c(".P",".MP"))
  KEGGPMPEnrich <- filter(KEGGPMPEnrich,P.value.P<0.05 | P.value.MP<0.05)
#  write.xlsx(KEGGPMPEnrich,"KEGGPMPEnrich.xlsx")

fnk<-str_c(groupCon,"/KEGGPMPEnrich.xlsx")
if (file.exists(fnk)){file.remove(fnk)}


  write.xlsx(KEGGPMPEnrich,str_c(groupCon,"/KEGGPMPEnrich.xlsx"))


  KEGGPMPEnrichDf <- data.frame(MapName=c(KEGGPMPEnrich$Map_Name.P,KEGGPMPEnrich$Map_Name.MP),
                                Num=c(KEGGPMPEnrich$Test.P,KEGGPMPEnrich$Test.MP),
                                PValue=c(KEGGPMPEnrich$P.value.P,KEGGPMPEnrich$P.value.MP),
                                RichFactor=c(KEGGPMPEnrich$richFactor.P,KEGGPMPEnrich$richFactor.MP),
                                Data=rep(c("P","MP"),each=nrow(KEGGPMPEnrich)),
                                stringsAsFactors = F)
  KEGGPMPEnrichDf <- filter(KEGGPMPEnrichDf,!is.na(MapName) & PValue<0.05)

  pKEGG <- ggplot(KEGGPMPEnrichDf,aes(x=RichFactor,y=MapName))+
    geom_point(aes(size=Num,color=-1*log10(PValue),shape=factor(Data,levels = c("P","MP")),alpha=0.8))+
    labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor")+
    scale_colour_gradient(low="#4682B4",high="#B22222")+
    scale_shape_discrete(name="Protien Number",labels=c("Proteome","Modified Proteome"))+
    guides(fill=F,alpha=F,shape=guide_legend(title=""))+
    theme(axis.title.x = element_text(family = "TNR",size=30),
          axis.text.x = element_text(family = "TNR",size = 20),
          axis.text.y = element_text(family = "TNR",size = 20,angle = 0,hjust = 1),
          axis.title.y = element_text(family = "TNR",size=30),
          legend.title = element_text(family = "TNR",size = 20),
          legend.text = element_text(family = "TNR",size = 20),
          axis.line.x = element_line(colour = "black",lineend = "round"),
          axis.line.y = element_line(colour = "black",lineend = "round"),
          plot.margin = margin(1,1,1,1,unit = "cm"),
          panel.background = element_blank(),
          panel.border = element_rect(fill = NA,colour = "black",inherit.blank = T))

  ggsave(str_c(groupCon,"/KEGG/KEGG_Enrichment.png"),plot = pKEGG,device = "png",width = 26,height = 28,units ="cm",dpi=300)
  font_add("TNR",regular='/database/wzhang/Omics/font/TimesNewRoman.ttf')
  ggsave(str_c(groupCon,"/KEGG/KEGG_Enrichment.pdf"),plot = pKEGG,device = "pdf",width = 26,height = 28)

  # P无差异 MP有差异（only MP）注释富集----
  # P有差异 MP有差异（both PMP）注释富集----
  # Pathway Map 整合 ----

  KEGGPro <- read.xlsx(str_c(pathPro,"/Result/Schema/3_3_4_KEGG/",groupCon,"/kegg.xlsx"),sheet=1)
  KEGGPro <- KEGGPro[!KEGGPro$Map_ID=="",]
  KEGGPro <- na.omit(KEGGPro,KEGGPro$Map_ID)

  KEGGMPro <- read.xlsx(str_c(pathMPro,"/",groupCon,"/kegg/kegg.xlsx"),sheet=1)
  KEGGMPro <- KEGGMPro[!KEGGMPro$Map_ID=="",]
  KEGGMPro <- na.omit(KEGGMPro,KEGGMPro$Map_ID)

  if(grepl(":",c(KEGGPro[1,2],KEGGMPro[1,2])) %>% sum()==2){
    species <- str_split_fixed(KEGGPro[,2],":",2)[,1] %>% unique()
    if(length(species)!=1) print("请检查物种信息 Please check species information")
  }else if(grepl("K",c(KEGGPro[1,2],KEGGMPro[1,2])) %>% sum()==2){
    species <- "ko"
  }else{print("请检查物种信息是否一致 Please check species information")}

  #此处考虑了上调下调和无差异的，merge后就包括了一边有差异一边无差异的部分。。按离散值处理，所以有两组数据所以2列即可
  gene.dataP <- data.frame(Protein_ID=c(difUpPro,difDownPro,noDiffPro),
                           Pcol=c(rep(1,length(difUpPro)),rep(-1,length(difDownPro)),rep(0,length(noDiffPro))),
                           stringsAsFactors = F)
  gene.dataMP <- data.frame(Protein_ID=c(difUpMPro,difDownMPro,noDiffMPro),
                            MPcol=c(rep(1,length(difUpMPro)),rep(-1,length(difDownMPro)),rep(0,length(noDiffMPro))),
                            stringsAsFactors = F)

  gene.data <- merge(gene.dataP,gene.dataMP,by="Protein_ID",all=T)
  gene.data <- merge(gene.data,unique(rbind(KEGGPro[,c(1:2,5)],KEGGMPro[,c(1:2,5)])),by="Protein_ID",all.x=T) #此处列号固定，因为kegg文件固定
  gene.data <- gene.data[-which(is.na(gene.data$Map_ID)),]


  #调整有不同状态肽段的蛋白
  gene.data$MPcol[which(gene.data$Protein_ID %in% intersect(difDownMPro,noDiffMPro))] <- -1
  gene.data$MPcol[which(gene.data$Protein_ID %in% intersect(difUpMPro,noDiffMPro))] <- 1
  gene.data$MPcol[which(gene.data$Protein_ID %in% intersect(difUpMPro,difDownMPro))] <- 0
  gene.data <- unique(gene.data)

  #调整路径，没找到pathview怎么设置输出路径
  tmpwd <- getwd()
  setwd(str_c(tmpwd,"/",groupCon,"/KEGG/map"))

  errorK <- c()
  for(m in names(table(gene.data$Map_ID))){
    PicExi <- dir() %>% str_remove("\\..*") %>% unique()
    if(m %in% PicExi) next
    gene.data.map <- gene.data[gene.data$Map_ID==m,c(2:ncol(gene.data),1)] %>%unique()
    #即上调又下调的修饰蛋白，储存K号，在后面标记紫色
    multiMK <- gene.data.map$`KEGG_id/KO`[which(gene.data.map$Protein_ID %in% intersect(difUpMPro,difDownMPro))]
    #蛋白组自建库可能有即上调又下调K号
    multiPK <- c()
    #对于相同K号的不同蛋白，如果上下调情况相同，上一句unique时会直接忽略，若不同，此处暂时改为0，储存该K号，在后面标记紫色
    if(gene.data.map$`KEGG_id/KO`[duplicated(gene.data.map$`KEGG_id/KO`)] %>% setequal(character(0))){
    }else{
      for(k in unique(gene.data.map$`KEGG_id/KO`[duplicated(gene.data.map$`KEGG_id/KO`)])){
        #同一个K号的行中，MPcol可能是NA、0、+-1，需要忽略NA，有冲突时在后面标记紫色
        tmp <- gene.data.map$MPcol[gene.data.map$`KEGG_id/KO`==k] %>% unique()
        if(is.na(tmp) %>% sum() > 0) tmp <- tmp[-which(is.na(tmp))]
        if(length(tmp)>1){
          gene.data.map$MPcol[gene.data.map$`KEGG_id/KO`==k] <- 0
          multiMK <- c(multiMK,k)
        }else if(length(tmp)==1 && !setequal(tmp,numeric(0))){
          gene.data.map$MPcol[gene.data.map$`KEGG_id/KO`==k] <- tmp
        }else{}

        #自建库中，蛋白数据也可能出现这种情况
        tmp <- gene.data.map$Pcol[gene.data.map$`KEGG_id/KO`==k] %>% unique()
        if(is.na(tmp) %>% sum() > 0) tmp <- tmp[-which(is.na(tmp))]
        if(length(tmp)>1){
          gene.data.map$Pcol[gene.data.map$`KEGG_id/KO`==k] <- 0
          multiPK <- c(multiPK,k)
        }else if(length(tmp)==1 && !setequal(tmp,numeric(0))){
          gene.data.map$Pcol[gene.data.map$`KEGG_id/KO`==k] <- tmp
        }else{}
      }
    }
    gene.data.map <- gene.data.map[,1:4] %>% unique()
    if(species!="ko"){
      rownames(gene.data.map) <- str_split_fixed(gene.data.map$`KEGG_id/KO`,":",2)[,2]
    }else{
      rownames(gene.data.map) <- gene.data.map$`KEGG_id/KO`
      m <- str_remove(m,"map")
    }

    # multicol <- which(gene.data.map$Protein_ID %in% intersect(difUpMPro,difDownMPro))
    #
    ##此处只考虑上调下调，所以按离散值处理，有两组数据所以2列即可，若有更多数据，此处需要将“2”修改
    gene.data.map <- gene.data.map[,1:2]
    tryCatch(expr = {
      p <- pathview(gene.data = gene.data.map,pathway.id = m,species = species,gene.idtype = "kegg",
                    discrete = list(gene=T),
                    limit = list(gene=1),
                    bins = list(gene=2),
                    plot.col.key=F,
                    low = list(gene=c("#4169E1")),
                    mid = list(gene="grey"),
                    high = list(gene="#F08080"),
                    na.col = "transparent",
                    kegg.native = T,kegg.dir=".")

      if(length(c(multiMK,multiPK))>0){
        #如果存在既up又down的蛋白，先确定对应在map图信息表中的行号,（现在p表中的信息是map图所有元素信息）
        #1:8列是固定信息列，后面是gene.data和根据genedata分配的颜色信息，一个gene有几个数据就有几列，2*ncol()
        cols.ts.gene0 <- p$plot.data.gene[,-(1:(8+ncol(gene.data.map)))]
        cols.ts.gene <- data.frame(as.vector(cols.ts.gene0$Pcol.col),as.vector(cols.ts.gene0$MPcol.col),stringsAsFactors = F)
        #修改修饰|蛋白部分的颜色为紫色
        if(sum(p$plot.data.gene$kegg.names %in% multiMK)>0) cols.ts.gene[p$plot.data.gene$kegg.names %in% multiMK,][2] <- "#9370DB"
        if(sum(p$plot.data.gene$kegg.names %in% multiPK)>0) cols.ts.gene[p$plot.data.gene$kegg.names %in% multiPK,][1] <- "#9370DB"
        p2 <- keggview.native(plot.data.gene = p$plot.data.gene[,1:8],
                              cols.ts.gene = cols.ts.gene,
                              plot.col.key=F,
                              pathway.name = m)

      }},error=function(e){errorK <- c(errorK,e)},finally = {}) #怎么输出error？？
    # unlink(str_c(m,".xml"),recursive = F,force = T)
    # unlink(str_c(m,".png"),recursive = F,force = T)
    file.remove(str_c(m,c(".xml",".png")))
    file.rename(str_c(m,".pathview.multi.png"),str_c(m,".png"))
  }
  #write.table(errorK,"errorMap.txt",quote = F,sep = "\t")
  setwd(tmpwd)

  # 表5 KEGG----
  data_table5 <- rbind(c("Map_ID","Map_Name",
                         rep(c("Differential expressed protein","Differential expressed modified protein",
                               "Correlated proteins-Differential expressed only in modified protein level",
                               "Correlated proteins-Differential expressed both in protein and modified protein level"),each=3)),
                       c("Map_ID","Map_Name",
                         rep(c("P value","richFactor","Enrichment"),4))) %>% as.data.frame(stringsAsFactors=F)
  colnames(data_table5_tmp) <- colnames(data_table5)
  data_table5 <- rbind(data_table5,data_table5_tmp)
  ##updating remove correlated columns
  data_table5 <- data_table5[,1:(length(data_table5)-6)]

  wb_table5 <- createWorkbook()
  addWorksheet(wb_table5,sheetName = "KEGG",tabColour = "#4682B4")
  mergeCells(wb_table5,sheet = "KEGG",cols = 1,rows = 1:2)
  mergeCells(wb_table5,sheet = "KEGG",cols = 2,rows = 1:2)
  mergeCells(wb_table5,sheet = "KEGG",cols = 3:5,rows = 1)
  mergeCells(wb_table5,sheet = "KEGG",cols = 6:8,rows = 1)
  #mergeCells(wb_table5,sheet = "KEGG",cols = 9:11,rows = 1)
  #mergeCells(wb_table5,sheet = "KEGG",cols = 12:14,rows = 1)

  writeData(wb_table5,"KEGG",data_table5,colNames = F,rowNames = F )
  saveWorkbook(wb_table5,str_c(groupCon,"/KEGG/表5-KEGG通路富集详情表.xlsx"),overwrite = T)

  # PPI----
  #输出蛋白列表for ppi.py
  proListPPI <- union(c(difUpPro,difDownPro,difExiPro,difInePro),c(difUpMPro,difDownMPro,difExiMPro,difIneMPro))
  if(length(proListPPI) > 2000){

  }
  write.table(proListPPI,str_c(groupCon,"/PPI/ProteinList.txt"),quote = F,col.names = F,row.names = F)

  ppiCommand <- str_c("python3 ",ppiPyPath,
                      " -i ",groupCon,"/PPI/ProteinList.txt",
                      " -s ",ppiSpecies,
                      " -d ",groupCon,"/PPI")
  system(command = ppiCommand,wait = T)
  # now <- Sys.time()
  # print("WAITING FOR STRING INTERACTIONS")
  # while(Sys.time() < now+waitingtime){
  #   if(file.exists(str_c(groupCon,"/PPI/StringInteractionsData.tsv"))){
  #     break()
  #   }else{
  #     print(".")
  #   }
  # }
  #然后文件夹中应有p2p_list.txt string_interactions.tsv

  p2pList <- read.table(str_c(groupCon,"/PPI/p2p_list.txt"),sep = "\t",header = T,quote = "",fill = T,check.names = F,stringsAsFactors = F)
  proString <- read.table(str_c(groupCon,"/PPI/StringInteractionsData.tsv"),sep = "\t",header = T,quote = "",check.names = F,stringsAsFactors = F)

  ##updating remove duplicate rows and output files
  p2pList <- unique(p2pList)
  proString <- unique(proString)
  write.table(p2pList,str_c(groupCon,"/PPI/p2p_list.txt"),quote = F,sep = "\t",col.names = T,row.names = F)
  write.table(proString,str_c(groupCon,"/PPI/StringInteractionsData.tsv"),quote = F,sep = "\t",col.names = T,row.names = F)

  # colnames(proString)[3:4] <- c("node1","node2")

  proString <- left_join(proString,p2pList,by=c("preferredName_A"="preferredName"))
  proString <- left_join(proString,p2pList,by=c("preferredName_B"="preferredName"))
  #####################################################################################0
  # 同一个stringid可能对应了不同的uniprotid，故string上的一对关系可能会变成多对关系， #0
  # 如AAA和BBB蛋白在string上检索后对应identity都是abc，                               #0
  # 那么在merge的时候abc和x有互作就会得到AAA~x,BBB~x的结果，图中会有2个蛋白节点和x相连#0
  #####################################################################################0

  ppiData <- data.frame(source=proString$queryItem.x,target=proString$queryItem.y,
                        stringsAsFactors = F)

  ppData <- data.frame(pro=unique(c(proString$queryItem.x,proString$queryItem.y)),
                       proUD=NA,MProUD=NA,
                       shape=NA,color=NA,
                       stringsAsFactors = F)

  ppData$proUD <- lapply(ppData$pro,function(x){
    y=""
    if(x %in% difUpPro) y <- str_c(y,"U")
    if(x %in% difExiPro) y <- str_c(y,"E")
    if(x %in% difDownPro) y <- str_c(y,"D")
    if(x %in% difInePro) y <- str_c(y,"I")
    if(x %in% noDiffPro) y <- str_c(y,"N")
    return(y)
  }) %>% unlist()
  ppData$MProUD <- lapply(ppData$pro,function(x){
    y=""
    if(x %in% difUpMPro) y <- str_c(y,"U")
    if(x %in% difExiMPro) y <- str_c(y,"E")
    if(x %in% difDownMPro) y <- str_c(y,"D")
    if(x %in% difIneMPro) y <- str_c(y,"I")
    if(x %in% noDiffMPro) y <- str_c(y,"N")
    return(y)
  }) %>% unlist()
  ppData$shape <- apply(ppData[,2:3],1,function(x){
    if((grepl("\\w",x)==c(T,F)) %>% sum() ==2){
      str_c("circle")
    }else if((grepl("\\w",x)==c(F,T)) %>% sum() ==2){
      str_c("triangle")
    }else if((grepl("\\w",x)==c(T,T)) %>% sum() ==2){
      str_c("rectangle")
    }})
  ppData$color <- apply(ppData[,2:3],1,function(x){
    # #B22222,#4682B4

    s <- str_c(x[1],x[2])
    if(!grepl("[UE]",s)) res="#F08080"
    else if(!grepl("[DI]",s)) res="#6495ED"
    else res="#DA70D6"

    return(res)
  })

  ppData$border <- apply(ppData[,2:3],1,function(x){
    if(grepl("[EI]",str_c(x[1],x[2]))) res = "T"
    else res="F"
    #return(res)
  })

  degree <- data.frame(pro=names(table(c(ppiData$source,ppiData$target))),
                       degree=as.numeric(table(c(ppiData$source,ppiData$target))),
                       stringsAsFactors = F)

  ppData <- merge(ppData,degree,by="pro",all=T)

  #print(head(ppData))
  write.xlsx(ppData,str_c(groupCon,"/PPI/ppdata.xlsx"))
  write.table(ppiData,str_c(groupCon,"/PPI/ppi.tsv"),quote = F,row.names = F,col.names = T,sep = "\t")
  #write.table(ppData,str_c(groupCon,"/2功能分析/2.3互作网络分析/ppdata.tsv"),quote=F,row.names = F,col.names = T,sep = "\t")
  #write.table(degree,str_c(groupCon,"/2功能分析/2.3互作网络分析/Degree.txt"),quote = F,row.names = F,col.names = T,sep = "\t")

  # 表6 PPI ----
  data_table6 <- inner_join(proINFO,ppData[,c(1,7,2,3)],by=c("Protein ID"="pro"))
  data_table6$proUD <- sapply(data_table6$proUD,function(x){
    if(x=="U") return("up")
    else if(x=="D") return("down")
    else if(x=="E") return(str_c("unique_",str_split(groupCon,"_vs_")[[1]][1]))
    else if(x=="I") return(str_c("unique_",str_split(groupCon,"_vs_")[[1]][2]))
    else if(x=="N") return("no significance")
    else return(NA)
  })
  data_table6$MProUD <- sapply(data_table6$MProUD,function(x){
    if(nchar(x)>1) return("both")
    else if(x=="U") return("up")
    else if(x=="D") return("down")
    else if(x=="E") return(str_c("unique_",str_split(groupCon,"_vs_")[[1]][1]))
    else if(x=="I") return(str_c("unique_",str_split(groupCon,"_vs_")[[1]][2]))
    else if(x=="N") return("no significance")
    else return(NA)
  })
  colnames(data_table6)[4:6] <- c("PPI degree","Expressed regulated","Modified peptide regulated")

  wb_table6 <- createWorkbook()
  addWorksheet(wb_table6,sheetName = "PPI",tabColour = "#4682B4")
  writeData(wb_table6,"PPI",data_table6,colNames = T,rowNames = F )
  saveWorkbook(wb_table6,str_c(groupCon,"/PPI/表6-PPI互作分析表.xlsx"),overwrite = T)

  # # Kinase----
  getInterKinaseNum <- function(x,y){which(intersect(x,y) %>% unique() %in% KS$KIN_ACC_ID) %>% length()}

  KSDB <- read.table(KSPath,sep = "\t",header = T,stringsAsFactors = F,skip = 3)
  #KSDB <- filter(KSDB,KIN_ORGANISM=="human",SUB_ORGANISM=="human")
  KS <- KSDB[,c(2,3,1,5,7,8)] %>% unique()
  # 
  # 
  # data_table7_tmp <- c(which(quanProList %>% unique() %in% KS$KIN_ACC_ID) %>% length(),
  #                      which(c(difUpPro,difDownPro,difExiPro,difInePro) %>% unique() %in% KS$KIN_ACC_ID) %>% length(),
  #                      which(quanMProList %>% unique() %in% KS$KIN_ACC_ID) %>% length(),
  #                      which(c(difUpMPro,difDownMPro,difExiMPro,difIneMPro) %>% unique() %in% KS$KIN_ACC_ID) %>% length(),
  #                      getInterKinaseNum(quanProList,quanMProList),
  #                      getInterKinaseNum(c(difUpPro,difDownPro,difExiPro,difInePro),noDiffMPro),
  #                      getInterKinaseNum(c(difUpMPro,difDownMPro,difExiMPro,difExiMPro),noDiffPro),
  #                      getInterKinaseNum(c(difUpPro,difDownPro,difExiPro,difInePro),c(difUpMPro,difDownMPro,difExiMPro,difExiMPro)))
  # 
  # # Kinase Venn----
  # proteinsVenn_K <- list()
  # proteinsVenn_K[["Kinases"]] <- intersect(quanProList,KS$KIN_ACC_ID)
  # proteinsVenn_K[["Phosphorylated Kinases"]] <- intersect(quanMProList,KS$KIN_ACC_ID)
  # proteinsVenn_K[["Differential Expressed Kinases"]] <- intersect(c(difUpPro,difDownPro),KS$KIN_ACC_ID)
  # proteinsVenn_K[["Differential Expressed Phosphorylated Kinases"]] <- intersect(c(difUpMPro,difDownMPro),KS$KIN_ACC_ID)
  # 
  # color_v <- c("dodgerblue", "goldenrod1", "darkorange1", "seagreen3", "orchid3")
  # 
  # venn_K <- venn.diagram(proteinsVenn_K,category.names=names(proteinsVenn_K),
  #                        col = color_v[1:length(proteinsVenn_K)],fill = color_v[1:length(proteinsVenn_K)],
  #                        margin=c(0.15,0.15,0.15,0.15),
  #                        lwd=1,lty=1,cat.cex=0.8,cex=0.8,sub.fontfamily="TNR",
  #                        filename=NULL)
  # font_add('SimSun',regular='/database/wzhang/Omics/font/simsun.ttc')
  # png(filename = str_c(groupCon,"/Kinase/Venn_Kinase.png"), width = 24,height = 20,units ="cm",bg="white",res=300,family = "WRYH")
  # grid.draw(venn_K)
  # dev.off()
  # pdf(file = str_c(groupCon,"/Kinase/Venn_Kinase.pdf"),width = 12,height = 11,family = "GB1")
  # grid.draw(venn_K)
  # dev.off()
  # # write.xlsx(trans2df(proteinsVenn_K),file = str_c(groupCon,"/Kinase/Venn.xlsx"),colWidths="auto")
  # #输出列表
  # wb_KinaseVenn <- createWorkbook()
  # groups <- names(proteinsVenn_K)
  # for(n in 1:length(proteinsVenn_K)){
  #   addWorksheet(wb_KinaseVenn,sheetName = paste(n,"Sets",sep = ""))
  #   setColWidths(wb_KinaseVenn,sheet = paste(n,"Sets",sep = ""),cols = 1:choose(4,n),widths = 20)
  #   addStyle(wb_KinaseVenn,sheet = paste(n,"Sets",sep = ""),rows = 1,cols = 1:choose(4,n),style = sty_header2)
  #   intersect_G <- t(combn(groups,n))
  #   prolist <- list()
  #   for(s in 1:nrow(intersect_G)){
  #     interpro <- Reduce(intersect,proteinsVenn_K[intersect_G[s,]])
  #     #print(interpro)
  #     prolist[[paste0(intersect_G[s,],collapse = "∩")]] <- interpro
  #   }
  #   res <- trans2df(prolist)
  #   writeData(wb_KinaseVenn,sheet=paste(n,"Sets",sep = ""),x=res)
  # 
  # }
  # saveWorkbook(wb_KinaseVenn,str_c(groupCon,"/Kinase/Venn_Kinase.xlsx"),overwrite = T)
  # 
  # # # Kinase Volcano----
  #  kinasesVolcano <- proteinsVolcano[proteinsVolcano$pro %in% c(proteinsVenn_K$`Kinases`,proteinsVenn_K$`Phosphorylated Kinases`),]
  # 
  # pVol_K <- ggplot(kinasesVolcano,aes(x=log2(FC),y=-log10(P)))+
  #   geom_point(aes(color=factor(col,levels = c("No significant change","only in phosphoprotein level",
  #                                              "only in protein level",
  #                                              "both in protein and phosphoprotein level"))),
  #              alpha = 0.4,size=2.5,shape=19)+
  #   scale_color_manual(NULL,values = c("#696969","#FFA500","#00BFFF","#000080"))+
  #   geom_hline(yintercept=-log10(0.05),linetype=2,color="#808080",size=0.8)+
  #   geom_vline(xintercept=c(log2(1/FCP),log2(FCP)),linetype=2,color="#808080",size=0.8)+
  #   labs()+
  #   scale_x_continuous(limits = c(-5,5),breaks = seq(-5,5,1))+
  #   scale_y_continuous(expand = c(0,.05),limits = c(0,ceiling(max(-log10(kinasesVolcano$P)))),breaks = seq(0,ceiling(max(-log10(kinasesVolcano$P))),1))+
  #   theme(legend.position = c(0.8,0.9),legend.background = element_blank(),legend.box.margin = margin(-4,2,2,2,unit = "pt"),
  #         legend.box = "vertical",legend.box.background = element_rect(colour = "#696969",size = 0.5),
  #         legend.key = element_blank(),legend.key.height = unit(.2,units = "cm"),legend.key.width=unit(.1,units = "cm"),
  #         legend.title = element_blank(),legend.text = element_text(family = "TNR",size = 20),
  #         axis.title.y = element_text(family = "TNR",size=30),
  #         axis.title.x = element_text(family = "TNR",size=30),
  #         axis.text.x = element_text(family = "TNR",size = 25,hjust = 1),
  #         axis.text.y = element_text(family = "TNR",size = 25,hjust = 1),
  #         axis.ticks.x = element_line(size = 1),axis.line.x = element_line(size = 0.6,colour = "black",lineend = "round"),
  #         axis.ticks.y = element_line(size = 1),axis.line.y = element_line(size = 0.6,colour = "black",lineend = "round"),
  #         panel.background = element_rect(fill = "white"))
  # 
  # ggsave(str_c(groupCon,"/Kinase/Volcano_Kinase.png"),pVol_K,width = 18,height = 18,units ="cm",dpi=300)
  # font_add("TNR",regular='/database/wzhang/Omics/font/TimesNewRoman.ttf')
  # ggsave(str_c(groupCon,"/Kinase/Volcano_Kinase.pdf"),pVol_K,width = 15,height = 15)
  # #pdf(file = str_c(groupCon,"/Kinase/Volcano_Protein.pdf"),width = 15,height = 15)
  # #pVol_K
  # #dev.off()
  # # # Kinase Cluster----
  #  Correlated_K <- intersect(proteinsVenn_K$`Kinases`,proteinsVenn_K$`Phosphorylated Kinases`)
  #  clu_K <- clu[str_extract(rownames(clu),".*?(?=:)") %in% Correlated_K,]
  # if(nrow(clu_K)>1){
  #   pheatmap(clu_K,cluster_cols = F,labels_col=c("Kinases","Phosphorylated Kinases"),
  #            show_rownames = F,show_colnames = T,angle_col = 45,width = 4,
  #            filename=str_c(groupCon,"/Kinase/FCcluster_Kinase.png"))
  #   pheatmap(clu_K,cluster_cols = F,labels_col=c("Kinases","Phosphorylated Kinases"),
  #            show_rownames = F,show_colnames = T,angle_col = 45,width = 3,
  #            filename=str_c(groupCon,"/Kinase/FCcluster_Kinase.pdf"))
  #   pheatmap(clu_K,cluster_cols = F,labels_col=c("Kinases","Phosphorylated Kinases"),
  #            show_rownames = T,fontsize_row=5,cellheight = 5,
  #            show_colnames = T,angle_col = 45,#width = 3,
  #            filename=str_c(groupCon,"/Kinase/FCcluster_Kinase_detail.png"))
  #   pheatmap(clu_K,cluster_cols = F,labels_col=c("Kinases","Phosphorylated Kinases"),
  #            show_rownames = T,fontsize_row=5,cellheight = 5,
  #            show_colnames = T,angle_col = 45,#width = 3,
  #            filename=str_c(groupCon,"/Kinase/FCcluster_Kinase_detail.pdf"))
  # }
  # 
  # 
  # # # # 表7 Kinase----
  # data_table7 <- c("kinases",
  #                  "Differential expressed kinases",
  #                  "phosphorylated kinases",
  #                  "Differential expressed phosphorylated kinases",
  #                  "Correlated kinases",
  #                  "Correlated kinases(Differential expressed only in protein level)",
  #                  "Correlated kinases(Differential expressed only in phosphoproteins level)",
  #                  "Correlated kinases(Differential expressed both in protein and phosphoprotein level)")
  # data_table7 <- rbind(data_table7,data_table7_tmp)
  # 
  # wb_table7 <- createWorkbook()
  # addWorksheet(wb_table7,sheetName = "Kinase",tabColour = "#4682B4")
  # writeData(wb_table7,"Kinase",data_table7,colNames = F,rowNames = F )
  # saveWorkbook(wb_table7,str_c(groupCon,"/Kinase/表7-关联激酶数量统计表.xlsx"),overwrite = T)
  # # K-S ----
  # # MproK <- inner_join(MProData2Dif,KS,by=c("Protein"="KIN_ACC_ID")) #激酶
  # # MproS <- inner_join(MProData2Dif,KS,by=c("Protein"="SUB_ACC_ID")) #底物
  # # #蛋白里有的激酶(key)，其蛋白和修饰表达情况，以及对应底物情况
   data_table8_tmp <- KS[KS$KIN_ACC_ID %in% quanProList,]
   proData3Diftmp <- proData3Dif[,c(1,2,ncol(proData3Dif)+-1:0)]
   if("Protein.Name" %in% colnames(proData3Diftmp))
     proData3Diftmp[,2] <- NA
   colnames(proData3Diftmp) <- c("pro","proname","FC","PValue")

  if("phosphoRS.Site.Probabilities" %in% colnames(MProData2Dif)){
    if("Protein.Names" %in% colnames(MProData2Dif)){
      proname<-lapply(MProData2Dif$Protein.Names, function(x){return(str_split(x,";")[[1]][1])}) %>% unlist()
    }else{
      proname<-NA
    }
    pos <- lapply(MProData2Dif$Modifications, function(x){
      sites <- str_split(x,"; ")[[1]]
      a <- c()
      for (site in sites) {
        if(grepl("[STY]\\d+\\(Phospho\\)",site)){
          a <- c(a, gsub("[STY]|(\\(Phospho\\))","",site))
        }
      }
      return(paste0(a, collapse = "; "))
    }) %>% unlist()
    aa <- lapply(MProData2Dif$Modifications, function(x){
      sites <- str_split(x,"; ")[[1]]
      a <- c()
      for (site in sites) {
        if(grepl("[STY]\\d+\\(Phospho\\)",site)){
          a <- c(a, gsub("\\d+\\(Phospho\\)","",site))
        }
      }
      return(paste0(a, collapse = "; "))
    }) %>% unlist()
    MProData2Diftmp <- data.frame(pro=lapply(MProData2Dif$Protein.Group.Accessions, function(x){return(str_split(x,"; ")[[1]][1])}) %>% unlist(),
                                  proname=proname,
                                  pos=pos,
                                  aa=aa,
                                  fc=MProData2Dif[,ncol(MProData2Dif)-1],
                                  p=MProData2Dif[,ncol(MProData2Dif)],
                                  stringsAsFactors = F)
  }else if(colnames(MProData2Dif)[1] == "Protein"){
    if("Protein.Name" %in% colnames(MProData2Dif)){
      proname<-MProData2Dif$Protein.Name
    }else{
      proname<-NA
    }
    MProData2Diftmp <- data.frame(pro=MProData2Dif$Protein,
                                  proname=proname,
                                  pos=MProData2Dif$Position,
                                  aa=MProData2Dif$Amino.acid,
                                  fc=MProData2Dif[,ncol(MProData2Dif)-1],
                                  p=MProData2Dif[,ncol(MProData2Dif)],
                                  stringsAsFactors = F)
  }else{
    if("Protein.Names" %in% colnames(MProData2Dif)){
      proname<-lapply(MProData2Dif$Protein.Names, function(x){return(str_split(x,";")[[1]][1])}) %>% unlist()
    }else{
      proname<-NA
    }
    pos <- c()
    aa <- c()
    pros <- lapply(MProData2Dif$Protein.Group.Accessions, function(x){return(str_split(x,"; ")[[1]][1])}) %>% unlist()
    for (i in 1:nrow(MProData2Dif)) {
      sites <- MProData2Dif$Modifications.in.Proteins[i]
      if(is.na(sites)){
        site <- MProData2Dif$Modifications[i]
        site <- gsub("(.+Phospho \\[)|(\\]$)","",site)
      }else{
        sites <- str_split(sites,"; ")[[1]]
        site <- sites[grep(paste0(pros[i], " \\d+"),sites)]
      }
      pro.sites <- strsplit(gsub("(.+\\[)|\\]","",site),"; ")[[1]]
      a <- c()
      b <- c()
      for (pro.site in pro.sites) {
        if(grepl("\\(", pro.site)){
          a <- c(a, substr(sub("\\(.+","",pro.site),2,nchar(sub("\\(.+","",pro.site))))
          b <- c(b, substr(pro.site, 1, 1))
        }else{
          a <- c(a, gsub("(.+\\[)|\\]","",strsplit(MProData2Dif$Positions.in.Proteins[i],"; ")[[1]][1]))
          b <- c(b, pro.site)
        }
      }
      pos <- c(pos, paste0(a, collapse = "; "))
      aa <- c(aa, paste0(b, collapse = "; "))
    }
    MProData2Diftmp <- data.frame(pro=lapply(MProData2Dif$Protein.Group.Accessions, function(x){return(str_split(x,"; ")[[1]][1])}) %>% unlist(),
                                  proname=proname,
                                  pos=pos,
                                  aa=aa,
                                  fc=MProData2Dif[,ncol(MProData2Dif)-1],
                                  p=MProData2Dif[,ncol(MProData2Dif)],
                                  stringsAsFactors = F)
  }
  MProData2Diftmp$PSFC <- apply(MProData2Diftmp[,-c(1:2)],1,function(x){
    str_c(x[1],"(",str_c(x[-1],collapse = ","),")")
  })

  MProData2Diftmpsum <- ddply(MProData2Diftmp,.(pro,proname),summarise,sumPSFC=str_c(PSFC,collapse = ";"))

  data_table8_tmp <- left_join(data_table8_tmp,proData3Diftmp,by=c("KIN_ACC_ID"="pro"))
  data_table8_tmp <- left_join(data_table8_tmp,MProData2Diftmpsum[,-2],by=c("KIN_ACC_ID"="pro"))
  data_table8_tmp <- left_join(data_table8_tmp,MProData2Diftmpsum,by=c("SUB_ACC_ID"="pro"))
  data_table8 <- data_table8_tmp[,c("KIN_ACC_ID","proname.x","GENE","FC","PValue","sumPSFC.x",
                                    "SUB_ACC_ID","proname.y","SUB_GENE","sumPSFC.y")]
  # # # ## K-S 弦图----
  # library(circlize)
  # library(RColorBrewer)
  # 
  # 
  # ccKS <- data.frame(K_from=data_table8_tmp$GENE,
  #                    Kpro=data_table8$KIN_ACC_ID,
  #                    S_to=data_table8$SUB_GENE,
  #                    Spro=data_table8$SUB_ACC_ID,
  #                    stringsAsFactors = F)
  # ccKS <- ccKS[ccKS$Kpro %in% c(difUpPro,difUpMPro,difDownPro,difDownMPro),]
  # ccKS <- ccKS[order(ccKS$K_from),]
  # ccKS <- ccKS[which(ccKS$S_to!=""),]
  # # ccKS <- left_join(ccKS,MProData2Diftmp[,1:2],by=c("Kpro"="pro"))
  # # ccKS <- left_join(ccKS,MProData2Diftmp[,1:2],by=c("Spro"="pro"))
  # ccFC <- data.frame(KS=c(ccKS$K_from,ccKS$S_to),
  #                    KSpro=c(ccKS$Kpro,ccKS$Spro),
  #                    stringsAsFactors = F) %>% unique()
  # ccFC <- left_join(ccFC,proData3Diftmp,by=c("KSpro"="pro"))
  # ccFC <- left_join(ccFC,MProData2Diftmp,by=c("KSpro"="pro"))
  # ccFC <- ccFC[,-6]
  # #print(ccFC)
  # 
  # colnames(ccFC) <- c("KS","KSpro","KSproname","PFC","PPValue",ifelse("phosphoRS.Site.Probabilities" %in% colnames(MProData2Dif),"MPseq","MPpos"),"MPAA","MPFC","MPPValue","PSFCsum" )
  # 
  # Pcol <- data.frame(PFC=sort(unique(ccFC$PFC)),
  #                    Pcol=colorRampPalette(c("blue","white","red"))(length(sort(unique(ccFC$PFC)))),
  #                    stringsAsFactors = F)
  # MPcol <- data.frame(MPFC=sort(unique(ccFC$MPFC)),
  #                     MPcol=colorRampPalette(c("blue","white","red"))(length(sort(unique(ccFC$MPFC)))),
  #                     stringsAsFactors = F)
  # 
  # ccFC <- left_join(ccFC,Pcol,by=c("PFC"="PFC"))
  # ccFC <- left_join(ccFC,MPcol,by=c("MPFC"="MPFC"))
  # 
  # 
  # #
  # png(str_c(groupCon,"/Kinase/Chord.png"),width = 1500,height = 1500,res=300)
  # circos.clear()
  # circos.par(start.degree=90,gap.degree=ifelse(nrow(ccKS)>800,0.3*800/nrow(ccKS),0.5),cell.padding = c(0, 0, 0, 0),track.height=0.02)
  # chordDiagramFromDataFrame(ccKS[,c(1,3)],order = unique(ccFC$KS),
  #                           directional = 0, annotationTrack = "grid",
  #                           preAllocateTracks=3)
  # # 设置pro FC 轨道
  # circos.trackPlotRegion(ylim = c(0, 1), panel.fun = function(x, y) {
  #   k = get.cell.meta.data("sector.index")
  #   xlim = get.cell.meta.data("xlim")
  #   ylim = get.cell.meta.data("ylim")
  #   i = get.cell.meta.data("sector.numeric.index")
  #   col=ccFC$Pcol[ccFC$KS==k] %>% unique()
  #   Npro <- col %>% length()
  #   n=1
  #   while(n<=Npro){
  #     circos.rect(xlim[2]*(n-1)/Npro,ylim[1],xlim[2]*n/Npro,ylim[2],col = col[n],border=F)
  #     n=n+1
  #   }
  # }, bg.border = F,track.index=3)
  # 
  # #设置 mpro FC 轨道
  # circos.trackPlotRegion(ylim = c(0, 1), panel.fun = function(x, y) {
  #   k = get.cell.meta.data("sector.index")
  #   xlim = get.cell.meta.data("xlim")
  #   ylim = get.cell.meta.data("ylim")
  #   i = get.cell.meta.data("sector.numeric.index")
  #   col=ccFC$MPcol[ccFC$KS==k] %>% unique()
  #   Npro <- col %>% length()
  #   n=1
  #   while(n<=Npro){
  #     circos.rect(xlim[2]*(n-1)/Npro,ylim[1],xlim[2]*n/Npro,ylim[2],col = col[n],border=F,shape="circle")
  #     n=n+1
  #   }
  # }, bg.border = F,track.index=2)
  # 
  # circos.track(track.index = 4, panel.fun = function(x, y) {
  #   xlim = get.cell.meta.data("xlim")
  #   ylim = get.cell.meta.data("ylim")
  #   sector.index = get.cell.meta.data("sector.index")
  #   circos.text(mean(xlim), mean(ylim), sector.index, col = "white", cex = 0.5, facing = "inside", niceFacing = TRUE)
  # }, bg.border = NA)
  # 
  # type <- c(structure(rep("Kinase",nrow(ccKS)),names=ccKS$K_from),structure(rep("Substrate",length(setdiff(ccKS$S_to,ccKS$K_from))),names=setdiff(ccKS$S_to,ccKS$K_from)))
  # type_color = structure(c(c("#DC143C","#228B22")), names = unique(type))
  # for(b in unique(type)) {
  #   model = names(type[type == b])
  #   highlight.sector(sector.index = model, track.index = 1, col = type_color[b],
  #                    text = b, text.vjust = -1, niceFacing = TRUE)
  # }
  # # b <- "Kinase"
  # # highlight.sector(sector.index = model, track.index = 1, col = type_color[b], text = b, text.vjust = -1, niceFacing = TRUE)
  # 
  # dev.off()
  # 
  # pdf(str_c(groupCon,"/Kinase/Chord.pdf"), width=12, height=12)
  # 
  # circos.clear()
  # circos.par(start.degree=90,gap.degree=ifelse(nrow(ccKS)>800,0.3*800/nrow(ccKS),0.5),cell.padding = c(0, 0, 0, 0),track.height=0.02)
  # chordDiagramFromDataFrame(ccKS[,c(1,3)],order = unique(ccFC$KS),
  #                           directional = 0, annotationTrack = "grid",
  #                           preAllocateTracks=3)
  # # 设置pro FC 轨道
  # circos.trackPlotRegion(ylim = c(0, 1), panel.fun = function(x, y) {
  #   k = get.cell.meta.data("sector.index")
  #   xlim = get.cell.meta.data("xlim")
  #   ylim = get.cell.meta.data("ylim")
  #   i = get.cell.meta.data("sector.numeric.index")
  #   col=ccFC$Pcol[ccFC$KS==k] %>% unique()
  #   Npro <- col %>% length()
  #   n=1
  #   while(n<=Npro){
  #     circos.rect(xlim[2]*(n-1)/Npro,ylim[1],xlim[2]*n/Npro,ylim[2],col = col[n],border=F)
  #     n=n+1
  #   }
  # }, bg.border = F,track.index=3)
  # 
  # #设置 mpro FC 轨道
  # circos.trackPlotRegion(ylim = c(0, 1), panel.fun = function(x, y) {
  #   k = get.cell.meta.data("sector.index")
  #   xlim = get.cell.meta.data("xlim")
  #   ylim = get.cell.meta.data("ylim")
  #   i = get.cell.meta.data("sector.numeric.index")
  #   col=ccFC$MPcol[ccFC$KS==k] %>% unique()
  #   Npro <- col %>% length()
  #   n=1
  #   while(n<=Npro){
  #     circos.rect(xlim[2]*(n-1)/Npro,ylim[1],xlim[2]*n/Npro,ylim[2],col = col[n],border=F,shape="circle")
  #     n=n+1
  #   }
  # }, bg.border = F,track.index=2)
  # 
  # circos.track(track.index = 4, panel.fun = function(x, y) {
  #   xlim = get.cell.meta.data("xlim")
  #   ylim = get.cell.meta.data("ylim")
  #   sector.index = get.cell.meta.data("sector.index")
  #   circos.text(mean(xlim), mean(ylim), sector.index, col = "white", cex = 0.5, facing = "inside", niceFacing = TRUE)
  # }, bg.border = NA)
  # 
  # type <- c(structure(rep("Kinase",nrow(ccKS)),names=ccKS$K_from),structure(rep("Substrate",length(setdiff(ccKS$S_to,ccKS$K_from))),names=setdiff(ccKS$S_to,ccKS$K_from)))
  # type_color = structure(c(c("#DC143C","#228B22")), names = unique(type))
  # for(b in unique(type)) {
  #   model = names(type[type == b])
  #   highlight.sector(sector.index = model, track.index = 1, col = type_color[b],
  #                    text = b, text.vjust = -1, niceFacing = TRUE)
  # }
  # # b <- "Kinase"
  # # highlight.sector(sector.index = model, track.index = 1, col = type_color[b], text = b, text.vjust = -1, niceFacing = TRUE)
  # 
  # dev.off()
  # 
  # # # 表8 K-S ----
  # colnames(data_table8) <- c("KIN_ACC_ID","KIN_ACC_Name","GENE","KINASE_FC (protein)","P-value (protein)",
  #                            "Phosphorylated Site-FC (备注：位置信息(氨基酸，磷酸化肽段差异倍数，Pvalue))",
  #                            "SUB_ACC_ID","SUB_ACC_Name","SUB_GENE",
  #                            "Phosphorylated Site-FC (备注：位置信息(氨基酸，磷酸化肽段差异倍数，Pvalue))")
  # 
  # wb_table8 <- createWorkbook()
  # addWorksheet(wb_table8,sheetName = "K-S",tabColour = "#4682B4")
  # writeData(wb_table8,"K-S",data_table8,colNames = T,rowNames = F )
  # saveWorkbook(wb_table8,str_c(groupCon,"/Kinase/表8-激酶底物对应关系详情表.xlsx"),overwrite = T)
  # 表3 关联蛋白表达----
  #蛋白信息+差异信息
  data_table3 <- left_join(proINFO,proData3Diftmp,by=c("Protein ID"="pro"))
  data_table3 <- data_table3[,-4]
  #+修饰差异信息
  data_table3 <- left_join(data_table3,MProData2Diftmp[,1:6],by=c("Protein ID"="pro"))
  data_table3 <- data_table3[,-6]
  #+GO信息
  data_table3_GOtmpall <- rbind(GOProEnrich[,c(1,2,5,12)],GOMProEnrich[,c(1,2,5,12)])
  data_table3_GOtmp <- cbind(rep(data_table3_GOtmpall$GO_ID,str_count(data_table3_GOtmpall$RefSeqs,",")+1),
                             rep(data_table3_GOtmpall$Term,str_count(data_table3_GOtmpall$RefSeqs,",")+1),
                             str_split(data_table3_GOtmpall$RefSeqs,",") %>% unlist()) %>% as.data.frame(stringsAsFactors=F)
  data_table3_GOtmp <- ddply(data_table3_GOtmp,.(V3),summarise,ID=str_c(V1,collapse = ";"),
                             Term=str_c(V2,collapse = ";"))
  data_table3 <- left_join(data_table3,data_table3_GOtmp,by=c("Protein ID"="V3"))
  #+KEGG信息
  data_table3_KEGGtmpall <- rbind(KEGGProEnrich[,c(1,2,10)],KEGGMProEnrich[,c(1,2,10)])
  #data_table3_KEGGtmpall <- rbind(KEGGProEnrich[,c(3,4,12)],KEGGMProEnrich[,c(3,4,12)])
  data_table3_KEGGtmp <- cbind(rep(data_table3_KEGGtmpall$Map_ID,str_count(data_table3_KEGGtmpall$Ref_Seq,"\\s")+1),
                               rep(data_table3_KEGGtmpall$Map_Name,str_count(data_table3_KEGGtmpall$Ref_Seq,"\\s")+1),
                               str_split(data_table3_KEGGtmpall$Ref_Seq,"\\s") %>% unlist()) %>% as.data.frame(stringsAsFactors=F)
  data_table3_KEGGtmp <- ddply(data_table3_KEGGtmp,.(V3),summarise,map=str_c(V1,collapse = ";"),
                               name=str_c(V2,collapse = ";"))
  data_table3 <- left_join(data_table3,data_table3_KEGGtmp,by=c("Protein ID"="V3"))
  #+PPI信息
  data_table3 <- left_join(data_table3,degree,by=c("Protein ID"="pro"))
  #+Kinase信息
  # data_table3 <- left_join(data_table3,KS[,2:3],by=c("Protein ID"="KIN_ACC_ID"))
  ##
  colnames(data_table3)[4:14] <- c(str_c("Protein FC (",groupCon,")"),"p-value","Modified Site","Amino acid",
                                   str_c("Modified peptide FC (",groupCon,")"),"p-value",
                                   "GO_ID","GO_Term","Map_ID","Map_Name","PPI Degree")#,"Kinase")
  data_table3 <- unique(data_table3)
  
  
  
  
  wb_table3 <- createWorkbook()
  addWorksheet(wb_table3,sheetName = "DifferentialExpression",tabColour = "#4682B4")
  writeData(wb_table3,"DifferentialExpression",data_table3,colNames = T,rowNames = F )
  saveWorkbook(wb_table3,str_c(groupCon,"/表3-关联蛋白差异表达详情表.xlsx"),overwrite = T)
  
  ##新增表1-关联蛋白数量统计表
  getInterPro <- function(x,y){intersect(x,y) %>% unique()}
  
  df_table3 <- data_table3[which(data_table3[,1] %in% getInterPro(quanProList,quanMProList)),]
  
  df_table1_1 = data_table3[which(data_table3[,1] %in% getInterPro(quanProList,quanMProList)),]
  df_table1_2 = data_table3[which(data_table3[,1] %in% (c(quanProList,quanMProList)%>% unique())),]
  
  wb_table1_1 <- createWorkbook()
  addWorksheet(wb_table1_1,sheetName = "Correlated proteins")
  writeData(wb_table1_1,"Correlated proteins",df_table1_1,colNames = T,rowNames = F )
  
  addWorksheet(wb_table1_1,sheetName = "Proteins and modifiedproteins")
  writeData(wb_table1_1,"Proteins and modifiedproteins",df_table1_2,colNames = T,rowNames = F )
  saveWorkbook(wb_table1_1,str_c(groupCon,"/表1-关联蛋白数量统计表-",groupCon,".xlsx"),overwrite = T)
  
  ##新增表2-关联蛋白差异表达统计表
  getInterPro <- function(x,y){intersect(x,y) %>% unique()}
  rownoPro <- union(intersect(which(data_table3[,4]<FCP),which(data_table3[,4]>1/FCP)),which(data_table3[,5]>0.05)) %>% unique()
  rowupPro <- intersect(which(data_table3[,5]<0.05),which(data_table3[,4]>FCP)) %>% unique()
  rowdownPro <- intersect(which(data_table3[,5]<0.05),which(data_table3[,4]<1/FCP)) %>% unique()
  rownoMPro <-union(intersect(which(data_table3[,8]<FCMP),which(data_table3[,8]>1/FCMP)),which(data_table3[,9]>0.05)) %>% unique()
  rowupMPro <- intersect(which(data_table3[,9]<0.05),which(data_table3[,8]>FCMP)) %>% unique()
  rowdownMPro <- intersect(which(data_table3[,9]<0.05),which(data_table3[,8]<1/FCMP)) %>% unique()
  
  df_table2_1 <- data_table3[getInterPro(rownoMPro,rownoPro),]
  df_table2_2 <- data_table3[getInterPro(rownoMPro,rowupPro),]
  df_table2_3 <- data_table3[getInterPro(rownoMPro,rowdownPro),]
  df_table2_4 <- data_table3[getInterPro(rowupMPro,rownoPro),]
  df_table2_5 <- data_table3[getInterPro(rowupMPro,rowupPro),]
  df_table2_6 <- data_table3[getInterPro(rowupMPro,rowdownPro),]
  df_table2_7 <- data_table3[getInterPro(rowdownMPro,rownoPro),]
  df_table2_8 <- data_table3[getInterPro(rowdownMPro,rowupPro),]
  df_table2_9 <- data_table3[getInterPro(rowdownMPro,rowdownPro),]
  
  wb_table2_1 <- createWorkbook()
  addWorksheet(wb_table2_1,sheetName = "Unchanged(Pro)_Unchanged(Mod)")
  writeData(wb_table2_1,"Unchanged(Pro)_Unchanged(Mod)",df_table2_1,colNames = T,rowNames = F )
  addWorksheet(wb_table2_1,sheetName = "Up(Pro)_Unchanged(Mod)")
  writeData(wb_table2_1,"Up(Pro)_Unchanged(Mod)",df_table2_2,colNames = T,rowNames = F )
  addWorksheet(wb_table2_1,sheetName = "Down(Pro)_Unchanged(Mod)")
  writeData(wb_table2_1,"Down(Pro)_Unchanged(Mod)",df_table2_3,colNames = T,rowNames = F )
  addWorksheet(wb_table2_1,sheetName = "Unchanged(Pro)_Up(Mod)")
  writeData(wb_table2_1,"Unchanged(Pro)_Up(Mod)",df_table2_4,colNames = T,rowNames = F )
  addWorksheet(wb_table2_1,sheetName = "Up(Pro)_Up(Mod)")
  writeData(wb_table2_1,"Up(Pro)_Up(Mod)",df_table2_5,colNames = T,rowNames = F )
  addWorksheet(wb_table2_1,sheetName = "Down(Pro)_Up(Mod)")
  writeData(wb_table2_1,"Down(Pro)_Up(Mod)",df_table2_6,colNames = T,rowNames = F )
  addWorksheet(wb_table2_1,sheetName = "Unchanged(Pro)_Down(Mod)")
  writeData(wb_table2_1,"Unchanged(Pro)_Down(Mod)",df_table2_7,colNames = T,rowNames = F )
  addWorksheet(wb_table2_1,sheetName = "Up(Pro)_Down(Mod)")
  writeData(wb_table2_1,"Up(Pro)_Down(Mod)",df_table2_8,colNames = T,rowNames = F )
  addWorksheet(wb_table2_1,sheetName = "Down(Pro)_Down(Mod)")
  writeData(wb_table2_1,"Down(Pro)_Down(Mod)",df_table2_9,colNames = T,rowNames = F )
  
  saveWorkbook(wb_table2_1,str_c(groupCon,"/表2-关联蛋白差异表达统计表-",groupCon,".xlsx"),overwrite = T)
  
  # ##新增表6-1-关联激酶数量统计表
  # kinases <- quanProList[which(quanProList %>% unique() %in% KS$KIN_ACC_ID)]
  # pho_kinases <- quanMProList[which(quanMProList %>% unique() %in% KS$KIN_ACC_ID)]
  # 
  # df_table6_1 <- data_table3[which(data_table3[,1] %in% (c(kinases,pho_kinases)%>% unique())),]
  # df_table6_2 <- data_table3[which(data_table3[,1] %in% getInterPro(kinases,pho_kinases)),]
  # 
  # wb_table6_1 <- createWorkbook()
  # addWorksheet(wb_table6_1,sheetName = "Kinases and phosphoKinases")
  # writeData(wb_table6_1,"Kinases and phosphoKinases",df_table6_1,colNames = T,rowNames = F )
  # addWorksheet(wb_table6_1,sheetName = "Correlated kinases")
  # writeData(wb_table6_1,"Correlated kinases",df_table6_2,colNames = T,rowNames = F )
  # 
  # saveWorkbook(wb_table6_1,str_c(groupCon,"/Kinase/表6-1-关联激酶数量统计表-",groupCon,".xlsx"),overwrite = T)
  # 
  # ##新增Cluster Kinase
  # df_table6_3 <- data_table3[which(data_table3[,1] %in% (Correlated_K %>% unique())),]
  # wb_table6_3 <- createWorkbook()
  # addWorksheet(wb_table6_3,sheetName = "Kinase Cluster")
  # writeData(wb_table6_3,"Kinase Cluster",df_table6_3,colNames = T,rowNames = F )
  # saveWorkbook(wb_table6_3,str_c(groupCon,"/Kinase/Cluster Kinase.xlsx"),overwrite = T)
  # 
  # ##新增Volcano Kinase
  # df_table6_4 <- data_table3[which(data_table3[,1] %in% (kinasesVolcano[,1] %>% unique())),]
  # wb_table6_4 <- createWorkbook()
  # addWorksheet(wb_table6_4,sheetName = "Volcano Kinase")
  # writeData(wb_table6_4,"Volcano Kinase",df_table6_4,colNames = T,rowNames = F )
  # saveWorkbook(wb_table6_4,str_c(groupCon,"/Kinase/Volcano Kinase.xlsx"),overwrite = T)
  
}



# 表1====
data_table1[1] <- "group"
writeData(wb_table1,"ProteinStatis",data_table1,colNames = F,rowNames = F )
saveWorkbook(wb_table1,"Statistics/表1-关联蛋白数量统计表-总览.xlsx",overwrite = T)
# 整体差异表达 Cluster histogram----
if(length(groupvs) != 1){
  data_table1_plot <- data.frame(group=rep(data_table1[-1,1],3),
                                 number=data_table1[-1,7:9] %>% as.vector() %>% as.numeric(),
                                 classify=rep(data_table1[1,7:9],each=nrow(data_table1)-1) %>% str_extract("(?<=\\().*(?=\\))"),
                                 #colour=rep(brewer.pal(3,"Set1"),each=3),
                                 stringsAsFactors = F)
  topLim <- ceiling(max(data_table1_plot$number)/50)*50+50 #扩大边框
  
  pDiffCorr <- ggplot(data_table1_plot,aes(x=classify,y=number,fill=group))+
    geom_bar(stat = 'identity',position = 'dodge',width = .75)+
    labs(x="",y="Number of Protein")+coord_flip()+
    scale_y_continuous(expand = c(0,0),limits = c(0,topLim),breaks = seq(0,topLim,50))+
    geom_text(aes(y=number+topLim/25,label=number),position=position_dodge(0.75),angle=0,size=5)+
    guides(guide_legend(title="Groups",keywidth=3,keyheight=5,label=F))+
    theme(axis.title.x = element_text(family = "TNR",size=28,vjust = -1.5),
          axis.title.y = element_blank(),
          axis.text.x = element_text(angle = -90,family = "TNR",size = 10,hjust = 1),
          axis.text.y = element_text(angle = 0,family = "TNR",size = 10),
          axis.ticks.x = element_line(size = 1),axis.line.x = element_line(colour = "black",lineend = "round"),
          axis.ticks.y = element_line(size = 1),axis.line.y = element_line(colour = "black",lineend = "round"),
          axis.line.x.top = element_line(colour = "black",lineend = "round"),
          panel.background = element_rect(fill = "white",linetype =3),panel.border = element_rect(fill = NA,colour = "black"),
          panel.grid = element_line(colour = "grey",linetype = 3),
          plot.margin = margin(1,1,1,1,unit = "cm"))
  font_add("TNR",regular='/database/wzhang/Omics/font/TimesNewRoman.ttf')
  ggsave("Statistics/StatisBarplot.png",plot = pDiffCorr,device = "png",width = 25,height = 15,units ="cm",dpi=300)
  font_add("TNR",regular='/database/wzhang/Omics/font/TimesNewRoman.ttf')
  ggsave("Statistics/StatisBarplot.pdf",plot = pDiffCorr,device = "pdf",width = 13,height = 10)
}
# 表2 ====
writeData(wb_table2,"DifferentialStatis",data_table2,colNames = F,rowNames = F )
saveWorkbook(wb_table2,"Statistics/表2-关联蛋白差异表达统计表-总览.xlsx",overwrite = T)

