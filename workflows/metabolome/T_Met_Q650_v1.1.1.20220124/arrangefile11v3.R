library(openxlsx)
library(reshape2)
library(dplyr)
library(stringi)
library(e1071)
# suppressMessages(library(MetAnalyzer))
# library(MetCleaning)
library(stringr)
options(stringsAsFactors = FALSE)
# log 函数


convert_num_to_char = function(x, prefix="FT", n=4){
  x = as.character(x)
  len = nchar(x)
  imp = rep("0", n-len)
  imp = paste(imp, collapse="")
  char = paste(prefix,imp, x, sep="",collapse="")
  return(char)
}




options(stringsAsFactors = FALSE)
arg = commandArgs(T)

# --- set input ---- #
path = arg[1]
setwd(path)
file <- "file10.xls"

data <- read.csv(file,header=T,sep="\t",check.names=FALSE)







# for(eachcol in colnames(data)){
#     data[,eachcol] = gsub("\n","",data[,eachcol])
# }

#write.table(data,file="filexx.xls",sep="\t",row.names=F,col.names=T,quote=FALSE)

if(file.exists(paste0(path,"/newname.xlsx"))){
    newname <- read.xlsx(paste0(path,"/newname.xlsx"), rowNames = F, check.names = F)
    newname <- newname[,1:2]
    Name <- melt(newname, id = colnames(newname)[1])
    inputname <- dplyr::select(Name, colnames(Name)[1], value) %>% filter(value != "")
    names(inputname) <- c("name", "group")
    inputname <- inputname[order(inputname$group),] #01.07  #保证同一组在表单排序在一起
}else{
    samplename <- colnames(idresults)[grep("-\\d+$", colnames(idresults))]
    inputname <- data.frame(name = samplename, group = str_remove(samplename, "-\\d+$"))
}
if ("QC" %in% inputname$group){
    inputname <- rbind(filter(inputname, group != "QC"), filter(inputname, group == "QC"))
}


for(eachcol in colnames(data)){
    if(!eachcol %in% unique(inputname$name)){
    data[,eachcol] = gsub("\n","",data[,eachcol])
    }
}

# 调整数据的列顺序
#dataColname = colnames(data)
annoName = colnames(data)[1:12]
QCsampleName = inputname[inputname$group == "QC" ,]$name
sampleName = inputname[inputname$group != "QC" ,]$name
newcolname = c(annoName,sampleName,QCsampleName,c("QC RSD"))
data = data[newcolname]
colnames(data) = sub("name","Name",colnames(data))
colnames(data) = sub("Mass Info","Mass",colnames(data))
colnames(data) = sub("Retention Time","RT",colnames(data))
colnames(data) = sub("Chinese me","ChineseName",colnames(data))

taball <- unique(inputname$group)

shape_func<- function(data){
    # 根据样本个数进行数据过滤
    # tabnoQC <- taball[taball != "QC"] 80%空值删除
    threshold <- 0.2
    k <- 1
    tmp <- data
    #sample_num <-length(inputname[inputname$group != "QC" ,]$name)*threshold
    #sample_name =unique(inputname[inputname$group != "QC",]$name)
    sample_num <-length(inputname$name)*threshold
    sample_name =unique(inputname$name)
    for (x in 1:nrow(data)){
        m <- 0
        #sample_2 <- data[x,colnames(data) %in% tabnoQC]
        sumna = sum(!is.na(data[x,colnames(data) %in% sample_name]))
        if (  sumna <= sample_num ){
            m <- m+1
        } 
        if (m==0){
            tmp[k,] <- data[x,]
            k <- k+1
        }
    }
    data <- tmp[1:(k-1),]
    return(data)
}



# 根据QC 组进行数据过滤

shapeQCfunc = function(data){
    #tabnoQC <- taball[taball != "QC"]
    threshold <- 0.66
    k <- 1
    tmp <- data
    sample_num <-length(inputname[inputname$group == "QC" ,]$name)*threshold
    qcsample_name <-unique(inputname[inputname$group == "QC" ,]$name)
    for (x in 1:nrow(data)){
        m <- 0
        #sample_2 <- data[x,colnames(data) =="QC"]
        sumna = sum(!is.na(data[x,colnames(data) %in% qcsample_name]))
        if ( sumna <= sample_num ){
            m <- m+1
        }
        if (m==0){
            tmp[k,] <- data[x,]
            k <- k+1
        }
    }
    data <- tmp[1:(k-1),]
    return(data)
}

if("QC" %in% inputname$group){
    data = shapeQCfunc(data)
}
# }else{
     data = shape_func(data)
# }
#data = shape_func(data)
write.table(data,file="file12.xls",sep="\t",row.names=F,col.names=T,quote=FALSE)
# 使用单组内的均值，对空值进行删除
if(FALSE){
    rowmean = function(x){
        x = as.numeric(x)
        #notnamean = mean()
        x[is.na(x)] = mean(x,na.rm=TRUE)
        x[is.infinite(x)] = mean(x,na.rm=TRUE)
        #print(x)
        return(x)
    }
    rowmeancut = function(x,mix){
        if(sum(!is.na(x))>0){
            mixdat = min(x[!is.na(x)])
            x[is.na(x)] = mixdat/2
            #print(x)
            return(x)
        }else{
            x = rep(mix/2,length(x))
        }
    }
    # 获取到样本值的全局最小值
    quanjumix = min(data %>% select(inputname[inputname$group != "QC",]$name) %>% as.matrix())
    
    #knndf = data.frame()
    knnlist = list()
    #data=preProcess(data,method="knnImpute",k=5)
    #samplegroup = unique(inputname$group[which(inputname$group!="QC")])
    samplegroup = unique(inputname$group)
    samplename = c()
    for(eachgroup in samplegroup){
        print(eachgroup)
        eachgroupsample = data[,colnames(data) %in% inputname[inputname$group==eachgroup,]$name]
        #knngroupample = impute.knn(as.matrix(eachgroupsample))$data
        # 用均值进行空值填充
        print(eachgroup)
        print("#################")
        #knngroupample = apply(eachgroupsample,1,rowmean)
        knngroupample = apply(eachgroupsample,1,rowmeancut,mix=quanjumix)
        print("#################")
        #knndf=cbind(knndf,as.data.frame(knngroupample))
        knnlist[[eachgroup]] =t(knngroupample)
        samplename = c(samplename,colnames(eachgroupsample))
        print(samplename)

    }

    knndf = data.frame(knnlist)
    colnames(knndf) = samplename
    #write.table(knndf,file="filexx.xls",sep="\t",row.names=F,col.names=T,quote=FALSE)
    for(eachcol in colnames(knndf)){
        data[,eachcol] = knndf[,eachcol]
        }

}




if(FALSE){
    # 利用knn方法对空值进行填充
    library(impute)
    #knndf = data.frame()
    knnlist = list()
    #data=preProcess(data,method="knnImpute",k=5)
    #samplegroup = unique(inputname$group[which(inputname$group!="QC")])
    samplegroup = unique(inputname$group)
    samplename = c()
    for(eachgroup in samplegroup){
        eachgroupsample = data[,colnames(data) %in% inputname[inputname$group==eachgroup,]$name]
        knngroupample = impute.knn(as.matrix(eachgroupsample))$data
        #knndf=cbind(knndf,as.data.frame(knngroupample))
        knnlist[[eachgroup]] = knngroupample
        samplename = c(samplename,colnames(knngroupample))
    }
    knndf = data.frame(knnlist)
    colnames(knndf) = samplename
    for(eachcol in colnames(knndf)){
        # names = strsplit(eachcol,"\\.")[[1]]
        # groupname = names[1]
        # samname = paste(names[2:length(names)],collapse="-")
        # print(samname)
        data[,eachcol] = knndf[,eachcol]
        }

}


if(TRUE){
    library(impute)
    # 数据进行KNN填充        
    samplegroup = unique(inputname$group)
    eachgroupsample = data[,colnames(data) %in% inputname[inputname$group %in% samplegroup,]$name]
    knngroupample = t(impute.knn(as.matrix(t(eachgroupsample)))$data)
    for(eachcol in colnames(knngroupample)){
        data[,eachcol] = knngroupample[,eachcol]
        }
    }





# write.table(command, file = "command_MVDA.txt", quote = F, sep = "\t", row.names = F, col.names = F,append = T) 

write.table(data,file="file11.xls",sep="\t",row.names=F,col.names=T,quote=FALSE)
