#参数1：.csv   参数2：neg/pos   参数3：路径 _vs_ 已默认

Arg <- commandArgs(T)
#file1 <- Arg[1]
#print(file1)
ion <- Arg[1]
print(ion)
path <- as.character(Arg[2])
sep <- "_"
print(path)
setwd(path)
# 
# file1 <- "NEG-dele-iso.csv"
# ion <- "neg"
# print(ion)
# sep <- "_vs_"
# path <- "E:\\07.12-统计分析P20180300154哈尔滨商业大学大鼠脑脊液非靶向代谢组学分析"
# setwd(path)

# file1 <- "POS-dele-iso.csv"
# ion <- "pos"
# print(ion)
# sep <- "_vs_"
# path <- "E:\\07.12-统计分析P20180300154哈尔滨商业大学大鼠脑脊液非靶向代谢组学分析"
# setwd(path)

library(openxlsx)
library(stringr)
library(dplyr)
options(stringsAsFactors = FALSE)
# 读入数据
file1 <- tolower(paste0(ion, "-dele-iso.csv"))
data <-read.csv(file1,sep=",",header=TRUE,encoding='UTF-8',check.names=F,stringsAsFactors = FALSE) 
data[data==0] <- NA
#读取标记名对应的样品名
#samples<-read.table('samples.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE)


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


#hits.forward分列获取score,adduct,description,labid**************************************************************
temp1 <- c("","","","")   
temp1 <- as.data.frame(t(temp1))  #建立空的数据框temp1

hits.forward <- data.frame()
for (i in 1: length(hits.forward_zhumetlib2)){
  if (hits.forward_zhumetlib2[i]!=""){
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
#colnames(data) <- str_replace_all(colnames(data),"\\.","-")  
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
# #expr <- expr[,order(colnames(expr)[1:ncol(expr)])]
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

#oneway***********************************************************************************************
#判断是否有两组至少两个通道有值
pan<-function(x){
  num<-length(x)-sum(is.na(x))
  if(num>=2){
    return(na.omit(x))
  }else{
    return(na.omit(x))
  }
}
#oneway单独列出表格

oneway<-read.table("oneway.txt",header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE)  #读取需要生信分析的oneway差异组数
folders2 <- gsub("\\|", "_", oneway[,1])
write.table(folders2, file = "folders2.txt", quote = F, sep = "\t", row.names = F, col.names = F)
wb <- createWorkbook()
for (i in 1:nrow(oneway)) {
  print(oneway[i,1])
  pvalue<-c()
  tab <- unlist(strsplit(as.character(oneway[i,1]),"\\|",perl = TRUE)) #tab************************************************
  #正态检验，统计true(p.value>0.05满足正态分布的个数)
  P.test<-c()
  n <- 0
  for(w in 1:nrow(expr)) {
    testexpr <- expr[w,]
    #testexpr <- as.numeric(testexpr)
    testexpr <- as.matrix(testexpr)
    sol <- shapiro.test(as.numeric(testexpr))
    P.test[w] <-sol$p.value
    if(P.test[w]>0.05){
      n <- n+1
    }else{
      n<- n
    }
  }
  outsummary <- summary(P.test>0.05)
  outsummary <- t(data.frame(a=names(outsummary),b=as.vector(outsummary)))
  write.table(outsummary,file = "summary.txt",quote = FALSE,sep = "\t",col.names = F,row.names = F)
  #**********************************************
  
  tmpexpr <- expr
  tmpexpr[ tmpexpr == 0] <- NA
  
  log_tmprawdata <- log2(tmpexpr) #待补充
  
  for (k in 1:nrow(tmprawdata)) {
    num<-0
    x<-c()
    A<-c()
    
    for (j in 1:length(tab)) {
      sample <- tab[j]
      sample_data <- log_tmprawdata[,grep(paste("^",sample,"-\\d+$",sep=""),colnames(log_tmprawdata),perl=TRUE)][k,]
      gp<-pan(as.numeric(sample_data))
      if(length(gp)>=2){
        num=num+1
        x<-c(x,gp)
        A<-c(A,rep(j,length(gp)))
      }
    }
    
    if(num>=2){
      A<-factor(A)
      lamp<-data.frame(x,A)
      lamp.acv<-aov(x~A,data = lamp)
      a<-summary(lamp.acv)
      pvalue[k]<-a[[1]]$`Pr(>F)`[1]
    }else{
      pvalue[k]<-1
    }
    
  }

  MEANdata <-c(1:nrow(tmprawdata))
  for(j in (1:length(tab))){
    data_clu<- tmprawdata[,grep(paste("^",tab[j],"-\\d+$",sep=""),colnames(tmprawdata))]
    MEANdata<-data.frame(MEANdata,data_clu,stringsAsFactors=FALSE,check.names=F)
  }
  MEANdata1 <-subset(MEANdata,select = -MEANdata)
  MEAN <- rowMeans(MEANdata1,na.rm=TRUE)
  sigsig<- data.frame(pvalue,MEAN)
  
  #增加预警信息
  group_mean <- as.factor(sub("-\\d+$","",colnames(MEANdata1),perl=TRUE)) 
  if (length(levels(group_mean)) != length(tab))  {
  cat(paste(oneway[i,1],"组名样本不对应",sep = ""), file= paste("组名样本不对应.txt",sep = ""),sep = "",append = TRUE)
  stop("--------Error!!!!Please check your sample----------")
  }
  
  rawdata <- cbind(tmprawdata,sigsig)
  
  
  rawdata$description <- ifelse(rawdata$`pvalue`<0.05, rawdata$description, NA)
  rawdata$adduct <- ifelse(rawdata$`pvalue`<0.05,rawdata$adduct, NA)
  
  rawdata2 <- rawdata %>% group_by(description) %>% arrange(desc(score), desc(MEAN))
  rawdata2_temp <- rawdata2
  rawdata2_temp$description <- tolower(rawdata2_temp$description)
  index <- duplicated(rawdata2_temp$description)
  rawdata2$description[index] <- NA
  rawdata2$adduct[index] <- NA
  rawdata2[rawdata2 == ""] <- NA
  
  rawdata2 <- rawdata2[order(rawdata2$description),]
  rawdata2 <- rawdata2[,1:ncol(rawdata2)-1]
  
  all_final <- data.frame(rawdata2[,1],rawdata2[,5:6],rawdata2[,ncol(rawdata2)],rawdata2[,2:3],rawdata2[,7:(ncol(rawdata2)-1)],check.names = FALSE)
  colnames(all_final)[1:6] <- c("name","adduct","description","ANOVA p value","m/z","rt(s)")
  all_final$sig <-  as.factor(ifelse(!is.na(all_final$description) & all_final$`ANOVA p value` < 0.05,'sig',NA))
  
  final_data <- all_final[order(all_final$sig,all_final$`ANOVA p value`),][,1:(ncol(all_final)-1)]
  #输出格式设置
  sty <- createStyle(fontName = "Arial", fontSize = 10)
  stytitle <- createStyle(fontSize = 10, fontName = "Arial",textDecoration = "bold", halign = "left", fgFill = "#CCCCCC")
  #差异标色
  sty_color <- createStyle(fgFill="yellow")
  
  len <- nrow(final_data[!is.na(final_data$description) & final_data$`ANOVA p value`<0.05,])
  
  addWorksheet(wb, sheet = oneway[i,1],gridLines = TRUE)
  addStyle(wb,sheet = oneway[i,1],sty,cols = 1:(ncol(final_data)+1),rows = 1:(nrow(final_data)+1),gridExpand = TRUE)
  addStyle(wb,sheet = oneway[i,1],stytitle,cols =1:ncol(final_data),rows =1,gridExpand = TRUE)
  if(len!=0){
    addStyle(wb, sheet=oneway[i,1], sty_color, cols = 2:3,rows = 2:(len+1), gridExpand = TRUE,stack=TRUE)
  }
  writeData(wb,sheet = oneway[i,1],final_data,colNames=TRUE,rowNames=FALSE)
  setColWidths(wb, sheet = oneway[i,1], cols =1:ncol(final_data), widths = "auto")
  
}
if (ion == "pos")
saveWorkbook(wb,"附件1_3ONEWAY分析POS.xlsx",overwrite =TRUE) else
saveWorkbook(wb,"附件1_4ONEWAY分析NEG.xlsx",overwrite =TRUE)

