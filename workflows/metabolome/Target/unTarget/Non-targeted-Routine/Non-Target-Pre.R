#由于预实验数据尚不规范，以下为使用方法及注意事项：
#————1.本代码只处理同时有zhumetlib、metlinlib查库的数据，若仅其一库，需调整24-27行
#————2.输入文件名中要包括pos或neg字符，以确定输出名称
#————3.样品命名不规范，可在48、49、50行手动调整；
#————4.样品数据不一定有QC，如果没有，注释49、50、52行，run第53行代码

#Rscript Non-Target-Pre.R path filename
#示例：Rscript Non-Target-Pre.R E:\Project\P20190600877\ hilic-pos.csv

Arg <- commandArgs(T)
path <- as.character(Arg[1])
file <- as.character(Arg[2])
setwd(path)

library(stringr)
library(dplyr)
library(openxlsx)
options(stringsAsFactors = FALSE)

data <- read.csv(file, sep=",", header=TRUE, encoding='UTF-8', check.names=F, stringsAsFactors = FALSE, na.strings = 0)

data <- subset(data, data$name!="")

hits.forward_zhumetlib <- data$hits.forward_zhumetlib 
hits.forward_metlinlib <- data$hits.forward_metlinlib
hits.forward_zhumetlib[hits.forward_zhumetlib==""] <- hits.forward_metlinlib[hits.forward_zhumetlib==""]
hits.forward_zhumetlib2 <- str_replace_all(hits.forward_zhumetlib, ";.*", "")

temp1 <- c("", "", "", "")   
temp1 <- as.data.frame(t(temp1))  

hits.forward <- data.frame()
for (i in 1 : length(hits.forward_zhumetlib2)){
  if (hits.forward_zhumetlib2[i]!=""){
    tmp <- unlist(str_match_all(hits.forward_zhumetlib2[i], "\\{.*?\\}"))
    tmp <- str_replace_all(tmp,"[\\{\\}]", "")
    hits.forward <-rbind(hits.forward, as.data.frame(t(tmp)))
  }
  else{
    hits.forward <-rbind(hits.forward, temp1)
  }
}
colnames(hits.forward) <- c("score", "adduct", "description", "labid")

First3data <- data.frame(data$name, data$mzmed, data$rtmed)
colnames(First3data) <- c("name", "m/z", "rt(s)")

expr <- data[,c(grep("[-\\.]?\\d+$", colnames(data), fixed = F))]
expr <- expr[,-c(grep("QC[-\\.]?\\d+$", colnames(expr), fixed=FALSE))]
QC <-data[,c(grep("QC[-\\.]?\\d+$", colnames(data), fixed=FALSE))]
MEAN <- rowMeans(expr, na.rm = T)
tmprawdata <- data.frame(First3data, hits.forward, expr, QC, MEAN, check.names = F)
#tmprawdata <- data.frame(First3data, hits.forward, expr, MEAN, check.names = F)

rawdata <- as.data.frame(tmprawdata %>% group_by(description) %>% arrange(desc(score), desc(MEAN)), check.name=F)
rawdata$description2 <- tolower(rawdata$description)
index <- duplicated(rawdata$description2)
rawdata$description[index] <- NA
rawdata$adduct[index] <- NA
rawdata[rawdata==""] <- NA

rawdata <- rawdata[order(rawdata$description),]
rawdata <- rawdata[,-c(grep("score", colnames(rawdata)),
                       grep("labid", colnames(rawdata)),
                       grep("MEAN", colnames(rawdata)),
                       grep("description2", colnames(rawdata)))]

if(str_detect(file, "pos")){
  write.xlsx(rawdata, file = "附件1_1POS.xlsx", colWidths = "auto")  #pos
}else write.xlsx(rawdata, file = "附件1_2NEG.xlsx", colWidths = "auto")  #neg

