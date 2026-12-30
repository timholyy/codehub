## 根据排机表对数据进行矫正。数据格式要求：（1）定量矩阵（2）排机表

library(openxlsx)
library(tibble)
library(stringr)
library(dplyr)
library(reshape2)
library(ggplot2)
library(stringi)
library(e1071)

getinputname = function(){
  if(file.exists("newname.xlsx")){
    newname <- read.xlsx("newname.xlsx", rowNames = F, check.names = F)
    newname <- newname[,1:2]
    Name <- melt(newname, id = colnames(newname)[1])
    inputname <- dplyr::select(Name, colnames(Name)[1], value) %>% filter(value != "")
    names(inputname) <- c("name", "group")
    inputname <- inputname[order(inputname$group),] #01.07  #保证同一组在表单排序在一起
  }else{
    samplename <- colnames(resdata)[grep("-\\d+$", colnames(resdata))]
    inputname <- data.frame(name = samplename, group = str_remove(samplename, "-\\d+$"))
  }
  if ("QC" %in% inputname$group){
    inputname <- rbind(filter(inputname, group != "QC"), filter(inputname, group == "QC")) 
  }
  return(inputname)
}

# 2 合并的数据进行矫正
giveSvmData=function(ClearData){
  inputname = getinputname()
  # 如果QC中一半以上的空值 ，则改行删除
   if(length(grep("QC",colnames(ClearData)))!=0){
       qcData = ClearData[,colnames(ClearData) %in% inputname[inputname$group == "QC",]$name]
       k <- 1
       tmp <- ClearData
       for (x in 1:nrow(qcData)){
          m <- 0
          sample_1 <- qcData[x,]
           print(sample_1)
           print(length(sample_1))
           print(sum(is.na(sample_1)))
           if (sum(is.na(sample_1))>(length(sample_1)/2)){
               m <- m+1
           }
           if (m==0){
               tmp[k,] <- ClearData[x,]
               k <- k+1
           }
       }
       ClearData <- tmp[1:(k-1),]
   }
  
  # print("过滤后的Cleardata")
  # print(head(ClearData))
  # print(dim(ClearData))
  # 读取排机表
  #infoFile = paste0(path,"/sample.information.csv")
  #sampleinfo = read.csv(file=infoFile,header=TRUE)
  sampleinfo = read.xlsx(orderfile)
  Orderr = sampleinfo[,c(1:2)]
  colnames(Orderr) = c("V1","V2")
  #Orderr = read.csv(file=infoFile, header=TRUE)
  #Orderr$V1 = stringi::stri_replace_all(str=Orderr$V1, replacement = ".", regex = "-")
  rownames(Orderr) = Orderr$V1
  sampleData = ClearData[,colnames(ClearData) %in% inputname[inputname$group != "QC",]$name]
  # # 添加删除条件，如果样本中的空值个数大于一半以上，进行删除
  if(TRUE){
     k <- 1
      tmp2 <- ClearData
       for (x in 1:nrow(sampleData)){
           m <- 0
           sample_1 <- sampleData[x,]
           if (sum(is.na(sample_1))>(length(sample_1)/2)){
               m <- m+1
           }
           if (m==0){
               tmp2[k,] <- ClearData[x,]
               k <- k+1
           }
      }
       ClearData <- tmp2[1:(k-1),]
  }
  data2 = ClearData
  # ###################### 得到完整的ClearData
  # 对 QC中的空值进行均值填充
  if(TRUE){
    rowmean = function(x){
      notnamean = mean(x[!is.na(x)])
      x[is.na(x)] = notnamean
      #print(x)
      return(x)
    }
    #knndf = data.frame()
    knnlist = list()
    #data=preProcess(data,method="knnImpute",k=5)
    #samplegroup = unique(inputname$group[which(inputname$group!="QC")])
    samplegroup = unique(inputname$group)
    samplename = c()
    for(eachgroup in samplegroup){
      print(eachgroup)
      eachgroupsample = data2[,colnames(data2) %in% inputname[inputname$group==eachgroup,]$name]
      #knngroupample = impute.knn(as.matrix(eachgroupsample))$data
      # 用均值进行空值填充
      print(eachgroup)
      #print(head(eachgroupsample))
      knngroupample = apply(eachgroupsample,1,rowmean)
      #print(head(eachgroupsample))
      #print(eachgroup)
      #print(groupmean)
      #knndf=cbind(knndf,as.data.frame(knngroupample))
      knnlist[[eachgroup]] =t(knngroupample)
      samplename = c(samplename,colnames(eachgroupsample))
    }
    
    knndf = data.frame(knnlist)
    colnames(knndf) = samplename
    #write.table(knndf,file="filexx.xls",sep="\t",row.names=F,col.names=T,quote=FALSE)
    for(eachcol in colnames(knndf)){
      # names = strsplit(eachcol,"\\.")[[1]]
      # groupname = names[1]
      # samname = paste(names[2:length(names)],collapse="-")
      # print(samname)
      data2[,eachcol] = knndf[,eachcol]
    }
  }
  ClearData = data2
  ############################################
  sampleData = ClearData[,colnames(ClearData) %in% inputname[inputname$group != "QC",]$name]
  annoData = ClearData[, !colnames(ClearData) %in% inputname$name]
  sampleOrder = Orderr[colnames(sampleData),2]
  sampleOrder = as.numeric(sampleOrder)   
  if(length(grep("QC",colnames(ClearData)))!=0){
    qcData = ClearData[,colnames(ClearData) %in% inputname[inputname$group == "QC",]$name]
    qcOrder = Orderr[colnames(qcData),2]
    qcOrder = as.numeric(qcOrder)
    qcData = apply(qcData,2,as.numeric)
    
    normalizer = lapply(1:nrow(qcData), function(i){
      print(i)
      
      qcMedian = median(qcData[i,])
      
      svr.reg = svm(qcOrder, qcData[i,])
      
      predict.QC <- summary(svr.reg)$fitted
      
      predict.sample <- predict(svr.reg, sampleOrder)
      
      QC.nor1 <- qcData[i,]/predict.QC
      
      sample.nor1 <- sampleData[i,]/predict.sample
      
      QC.nor1 = QC.nor1*qcMedian
      
      sample.nor1 = sample.nor1 * qcMedian
      
      QC.nor1[is.nan(unlist(QC.nor1))] <- NA
      QC.nor1[is.infinite(unlist(QC.nor1))] <- NA
      QC.nor1[is.na(unlist(QC.nor1))] <- NA
      QC.nor1[which(unlist(QC.nor1) < 0)] <- NA
      sample.nor1[is.nan(unlist(sample.nor1))] <- NA
      sample.nor1[is.infinite(unlist(sample.nor1))] <- NA
      sample.nor1[is.na(unlist(sample.nor1))] <- NA
      sample.nor1[which(unlist(sample.nor1) < 0)] <- NA
      list(QC.nor1=QC.nor1, sample.nor1=sample.nor1)
    })
    
    qcData.norm = do.call(rbind, lapply(normalizer, function(x){x$QC.nor1}))
    sampleData.norm = do.call(rbind, lapply(normalizer, function(x){x$sample.nor1}))
    
    result = cbind(annoData, sampleData.norm, qcData.norm)
    
    return(result)
  }else{
    return(ClearData)
  }
}






path = "C:\\Users\\zylu.APTDC\\Desktop\\籍淑贤数据矫正"
setwd(path)
datafile = "Amide.xlsx"
orderfile = "sequence.xlsx"
# 读取cleardata
rawdata = read.xlsx(datafile)
rawdata[rawdata==0]=NA
cleardata = giveSvmData(rawdata)
write.table(cleardata,file="Amide_new.xls",sep="\t",row.names = FALSE)



