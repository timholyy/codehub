#参数1：.csv  参数2：VIP信息xlsx   参数3：neg/pos   参数4：路径 _vs_ 已默认

Arg <- commandArgs(T)
#file1 <- Arg[1]
#print(file1)
#file2 <- Arg[2]
#print(file2)
ion <- as.character(Arg[1])  #point out pos/neg ion
#print(ion)
path <- as.character(Arg[2])
#sep <- as.character(Arg[4])
sep <- "_vs_"
print(path)
setwd(path)
#
#适用于服务器代码出VIP，结果名为neg-dele-iso.csv,VIP-NEG.xlsx
library(openxlsx)
library(stringr)
library(dplyr)
options(stringsAsFactors = FALSE)
# 读入数据
file1 <- tolower(paste0(ion, "-dele-iso.csv"))
file2 <- paste0(toupper(paste0("vip-", ion)), ".xlsx")

print(ion)
print(file1)
print(file2)

data <-read.csv(file1,sep=",",header=TRUE,encoding='UTF-8',check.names=F,stringsAsFactors = FALSE,na.string=c(0))
data[data==0] <- NA

#去除表格计算RSD≤0.3的无用数据*******************************************************************************
data <- subset(data,data$name!="")

#合并hit.forward信息（麻烦，用下面的方法）********************************************************************
# hits.forward <- c()
# for (i in 1:length(hits.forward_zhumetlib)){
#   if (hits.forward_zhumetlib[i]!=""){
#     hits.forward[i] = hits.forward_zhumetlib[i] 
#   }else{
#     hits.forward[i] = hits.forward_metlinlib[i] 
#   }
# }

#补全hits.forward_zhumetlib信息*******************************************************************************
hits.forward_zhumetlib <- data$hits.forward_zhumetlib 
hits.forward_metlinlib <- data$hits.forward_metlinlib
hits.forward_zhumetlib[hits.forward_zhumetlib==""] <- hits.forward_metlinlib[hits.forward_zhumetlib==""] #以metlinlib补全zhumetlib
hits.forward_zhumetlib2 <- str_replace_all(hits.forward_zhumetlib,";.*","")  #保留；前第一个信息

#外包回来只有zhumetlib
# hits.forward_zhumetlib <- data$hits.forward_zhumetlib
# hits.forward_zhumetlib2 <- str_replace_all(hits.forward_zhumetlib,";.*","") 

#以前的项目只有hits.forward
#hits.forward_zhumetlib <- data$hits.forward
#hits.forward_zhumetlib2 <- str_replace_all(hits.forward_zhumetlib,";.*","") 
#hits.forward分列获取score,adduct,description,labid**************************************************************
temp1 <- c("","","","")   
temp1 <- as.data.frame(t(temp1))  #建立空的数据框temp1

hits.forward <- data.frame()
for (i in 1: length(hits.forward_zhumetlib2)){
  if (hits.forward_zhumetlib2[i]!=""){
  #if (!is.na(hits.forward_zhumetlib2[i])){
    tmp <- unlist(str_match_all(hits.forward_zhumetlib2[i],"\\{.*?\\}"))
    tmp <- str_replace_all(tmp,"[\\{\\}]","")
    hits.forward <-rbind(hits.forward,as.data.frame(t(tmp)))
  }
  else{
    hits.forward <-rbind(hits.forward,temp1)
  }
}
colnames(hits.forward) <- c("score","adduct","description","labid")

#提取表达量及QC************#HILIC常用情况***********************************************************************************
colnames(data) <- str_replace_all(colnames(data),".HILIC.*","")  #HILIC常用情况
#colnames(data) <- str_replace_all(colnames(data),paste(".",ion,"*", sep=""),"") 
#colnames(data) <- str_replace_all(colnames(data),"\\.","-") 
#colnames(data) <- str_replace_all(colnames(data),"\\.(\\d+$)","-\\1")  #100行 防止1-12V0-12（防止这个情况的
#colnames(data) <- str_replace_all(colnames(data),"\\.([0-9]+$)","-\\1")  #备用
expr <- data[,c(grep("-\\d+$",colnames(data),fixed=FALSE))]
expr <- expr[,-c(grep("QC-\\d+$",colnames(expr),fixed=FALSE))] 
expr <- apply(expr,2,as.numeric)
#expr <- expr[,order(colnames(expr)[1:ncol(expr)])] #排序
QC <-data[,c(grep("QC-\\d+$",colnames(data),fixed=FALSE))]


#提取表达量及QC*********#pos neg常用情况***********************************************************************

# colnames(data) <- str_replace_all(colnames(data),paste(ion,".*", sep=""),"")  #pos neg常用情况
# colnames(data) <- str_replace_all(colnames(data),"\\.","-")  #常用情况
# expr <- data[,c(grep("-\\d+$",colnames(data),fixed=FALSE))] 
# expr <- expr[,-c(grep("QC-\\d+$",colnames(expr),fixed=FALSE))] 
# expr <- expr[,order(colnames(expr)[1:ncol(expr)])]
# QC <-data[,c(grep("QC-\\d+$",colnames(data),fixed=FALSE))]

#提取表达量及QC*********#可能出现的各种情况暂时用不到*************************************************************
#colnames(data) <- str_replace_all(colnames(data),"hilic.*","") 
#colnames(data) <- str_replace_all(colnames(data),"\\s","-")  #new情况

#colnames(data) <- str_replace_all(colnames(data),"hilic.*","")
#colnames(data) <- str_replace_all(colnames(data),"\\.","-") 
# expr <- data[,c(grep("-\\d+$",colnames(data),fixed=FALSE))]
# expr <- expr[,order(colnames(expr)[1:ncol(expr)])]
# QC <-data[,c(grep("QC\\d+$",colnames(data),fixed=FALSE))]

##P20180300145 pos**********************************
# colnames(data) <- str_replace_all(colnames(data),".HILIC.*","")  
# expr <- data[,c(grep("\\d+$",colnames(data),fixed=FALSE))] 
# expr <- expr[,-c(grep("QC\\d+$",colnames(expr),fixed=FALSE))] 
# expr <- expr[,order(colnames(expr)[1:ncol(expr)])]
# QC <-data[,c(grep("QC\\d+$",colnames(data),fixed=FALSE))]
# #***********************************************************************************************
# 
# ##P20180400160 pos**********************************
# colnames(data) <- str_replace_all(colnames(data),".HILIC.*","")
# colnames(data) <- str_replace_all(colnames(data),"\\.","-")
# expr <- data[,c(grep("-\\d+$",colnames(data),fixed=FALSE))] 
# #expr <- expr[,-c(grep("QC\\d+$",colnames(expr),fixed=FALSE))] 
# expr <- expr[,order(colnames(expr)[1:ncol(expr)])]
# QC <-data[,c(grep("QC\\d+$",colnames(data),fixed=FALSE))]
# #***********************************************************************************************
# 
# ##P20180400228 pos**********************************
# colnames(data) <- str_replace_all(colnames(data),paste(ion,".*", sep=""),"") 
# expr <- data[,c(grep("\\d+$",colnames(data),fixed=FALSE))] 
# expr <- expr[,-c(grep("QC\\d+$",colnames(expr),fixed=FALSE))] 
# expr <- expr[,order(colnames(expr)[1:ncol(expr)])]
# QC <-data[,c(grep("QC\\d+$",colnames(data),fixed=FALSE))]
#***********************************************************************************************


#合并生成tmprawdata(包含"name","m/z","rt(s)",样品表达量及QC)***********************************************************************************************

First3data <- data.frame(data$name,data$mzmed,data$rtmed)  #常用情况 存疑
#First3data <- data.frame(data$name,data$mz,data$rt)  #已经统一
colnames(First3data) <- c("name","m/z","rt(s)")
tmprawdata <- cbind(First3data,hits.forward[,1:3],expr,QC)

#write.xlsx(tmprawdata,"tmp.xlsx")
#分组增加VIP等信息***********************************************************************************************

sheetname <- getSheetNames(file2)

wb <- createWorkbook()

for (i in (1:length(sheetname))){
  print(sheetname[i])
 
  tab <- str_replace_all(sheetname[i],"\\s","")
  tab <- str_split_fixed(tab,sep,2) 
  
  pvalue <- c()
  Foldchange<- c()
  MEAN <- c()
    for (m in 1:nrow(tmprawdata)){
      A1 <- as.numeric(tmprawdata[m,grep(paste("^",tab[1],"-\\d+$",sep=""),names(tmprawdata),fixed=F)])
      A2 <- as.numeric(tmprawdata[m,grep(paste("^",tab[2],"-\\d+$",sep=""),names(tmprawdata),fixed=F)])
      if ((sum(is.na(A1)) <= length(A1)/2)&(sum(is.na(A2)) <= length(A2)/2)){   
	  pvalue<-c(pvalue,t.test(A1,A2,alternative ="two.sided",var.equal = TRUE)$p.value)
      Foldchange<- c(Foldchange,mean(A1,na.rm=TRUE)/mean(A2,na.rm=TRUE))
      }else{
	  pvalue<-c(pvalue,NA)
	  Foldchange<- c(Foldchange,NA)
	  }
	  MEAN <- c(MEAN,mean(c(A1,A2),na.rm=TRUE))
    }
  sigsig<- data.frame(Foldchange,pvalue,MEAN)  
  #colnames(sigsig) <- c("Fold change","p-value","MEAN")
  
  data1 <- read.xlsx(xlsxFile = file2, sheet = i, colNames = T,check.names = F)
  VIPdata <- data.frame(name = data1[,1],VIP = data1[,4])
  tmprawdata2 <- cbind(sigsig,tmprawdata)
  
  #正负离子单独去冗余前所有信息rawdata
  rawdata <- merge(VIPdata,tmprawdata2,by = "name",all= TRUE)  
  
  rawdata$description <- ifelse(rawdata$VIP>1&rawdata$`pvalue`<0.1, rawdata$description, NA)
  rawdata$adduct <- ifelse(rawdata$VIP>1&rawdata$`pvalue`<0.1,rawdata$adduct, NA)

  rawdata2 <- rawdata %>% group_by(description) %>% arrange(desc(score), desc(MEAN))
  rawdata2_temp <- rawdata2
  rawdata2_temp$description <- tolower(rawdata2_temp$description)
  index <- duplicated(rawdata2_temp$description)
  rawdata2$description[index] <- NA
  rawdata2$adduct[index] <- NA
  rawdata2[rawdata2 == ""] <- NA
  
  rawdata2 <- rawdata2[order(rawdata2$description),]
  
  #rawdata2 <- as.data.frame(rawdata2)
  #halfdata1 <- data.frame(rawdata2$name,rawdata2$adduct,rawdata2$description,rawdata2$VIP,rawdata2$`Foldchange`,rawdata2$`pvalue`,rawdata2$`m/z`,rawdata2$`rt(s)`)
  #colnames(halfdata1) <- c("name","adduct","description","VIP","Fold change","p-value","m/z","rt(s)")
  #halfdata2 <-rawdata2[,11:ncol(rawdata2)]
  #rawdata3 <- cbind(halfdata1,halfdata2) 
  
  sty <- createStyle(fontName = "Arial", fontSize = 10)
  
  addWorksheet(wb, sheet = sheetname[i],gridLines = TRUE)
  addStyle(wb,sheet = sheetname[i],sty,cols = 1:(ncol(rawdata2)+1),rows = 1:(nrow(rawdata2)+1),gridExpand = TRUE)
  writeData(wb,sheet = sheetname[i],rawdata2,colNames=TRUE,rowNames=FALSE)
  setColWidths(wb, sheet = sheetname[i], cols =1:ncol(rawdata2), widths = "auto")
 
}
saveWorkbook(wb,paste(ion,".xlsx",sep = ""),overwrite =TRUE)
  #tmp <- rawdata2[,11:ncol(rawdata2)][,order(colnames(rawdata2)[11:ncol(rawdata2)])]

