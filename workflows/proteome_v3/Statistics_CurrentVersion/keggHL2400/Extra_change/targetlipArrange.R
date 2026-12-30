rm(list=ls())
library(openxlsx)
library(dplyr)
library(stringr)
options(stringsAsFactors=FALSE)
args = commandArgs(T)


path = as.character(args[1])


###该函数整理存储样本及分组信息
getinputname = function(path=NULL){
    if(is.null(path)){
        newname = "newname.xlsx"
    }else{
        newname = paste(path,"newname.xlsx")
    }
    inputname = read.xlsx(newname,check.names=FALSE) 
    names(inputname) = c("sample","group")
    inputname=filter(inputname,!is.na(inputname$sample))
    return(inputname)
}



###数据预处理原始文件
rawfile = paste(path,"file10.xls",sep="/")
alldf=read.csv(rawfile,sep="\t",header=TRUE,check.names=FALSE)
##修改列名与原始流程一致
colnames(alldf)[1:5]<-c("analyte.name","mass.infor","RT/min","Rej.","Class")

LipidIon = lapply(alldf$analyte.name,function(x){
    str_replace_all(x,"/","_")
}) %>% unlist()

LipidGroupsum = lapply(LipidIon,function(x){
    aa = str_extract_all(x,"\\(.*\\)")
    aa = str_replace_all(aa,"\\(|\\)","")
    if(grepl("_",aa)){
        bb = lapply(str_split(aa,"_"),function(x){
             str_split(x,"\\:")
        })
        dd = apply(data.frame(bb),2,as.numeric)
        ee = apply(dd,1,sum,na.rm=TRUE) %>% as.vector()
        str_c(ee[1],ee[2],sep=":")
    }else{
        aa 
    }
}) %>% unlist()


LipidGroup = paste0(alldf$Class,"(",LipidGroupsum,")")

mzlist = lapply(alldf$mass.infor,function(x){
    str_split(x,"/")[[1]][1]
}) %>% unlist()

FAN = lapply(LipidIon,function(x){
    aa = str_extract_all(x,"\\(.*\\)")
    aa = str_replace_all(aa,"\\(|\\)","")
}) %>% unlist()

alldf = mutate(alldf,name = paste0("M",mzlist,"T",ceiling(`RT/min`)),LipidIon=LipidIon,
LipidGroup=LipidGroup,FattyAcid=paste0("(",FAN,")"))


###无实际意义仅是复制脂质代码
FAlist = lapply(FAN,function(x){
    bb = c()
    if(grepl("_",x)){
        aa = str_split(x,"_") %>% unlist()
        print(aa)
        for(i in c(1:4)){
            print(i)
            if(i<=length(aa)){
                print(aa[i])
                bb = c(bb,paste0("(",aa[i],")"))
            }else{
                bb=c(bb,NA)
            }
        }
        return(bb)
    }else{
        return(c(paste0("(",x,")"),NA,NA,NA))
    }
})
FAdf = do.call(rbind,FAlist)
colnames(FAdf) = c("FA1","FA2","FA3","FA4")

#合并数据完毕
alldataf = cbind(alldf,FAdf)



colnames(alldataf)=str_replace_all(colnames(alldataf),"analyte.name","IonFormula")
colnames(alldataf)=str_replace_all(colnames(alldataf),"mass.infor","CalcMz")
colnames(alldataf)=str_replace_all(colnames(alldataf),"RT/min","RT-(min)")
inputname = getinputname()
alldataf = alldataf[,c(c("Rej.","name","LipidIon","LipidGroup","Class","HMDB","PubChem","KEGG","FattyAcid","FA1","FA2","FA3","FA4","CalcMz","IonFormula","RT-(min)"),inputname$sample)]
##标品未到删掉胆固醇
alldataf=alldataf[alldataf$LipidIon!="Cholesterol",]
write.table(alldataf,file = "alldata-df.xls",sep="\t",row.names=FALSE,col.names=TRUE)

#该函数对代谢物进行过滤，保留一半以上样本有值的脂质
shape_func<- function(data){
    threshold <- 0.5
    k <- 1
    tmp <- data
    sample_num <-length(inputname[inputname$group != "QC" ,]$sample)*threshold
    sample_name =unique(inputname[inputname$group != "QC" ,]$sample)
    for (x in 1:nrow(data)){
        m <- 0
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



##该函数对代谢物进行过滤，仅保留2/3以上QC样本有值的脂质
shapeQCfunc = function(data){
    threshold <- 0.66
    k <- 1
    tmp <- data
    sample_num <-length(inputname[inputname$group == "QC" ,]$sample)*threshold
    qcsample_name <-unique(inputname[inputname$group == "QC" ,]$sample)
    for (x in 1:nrow(data)){
        m <- 0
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
    data = shapeQCfunc(alldataf)
}else{
	data=alldataf
}

data = shape_func(data)

##存储过滤后的数据
num<-c(1:nrow(data))
data$`Rej.`<-paste0(data$`Rej.`,num)
write.table(data,file = "final-out.xls",sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)


####knn对数据进行填充
if(TRUE){
    library(impute)
    samplegroup = unique(inputname$group)
    eachgroupsample = data[,colnames(data) %in% inputname[inputname$group %in% samplegroup,]$sample]
    knngroupample = t(impute.knn(as.matrix(t(eachgroupsample)))$data)
    for(eachcol in colnames(knngroupample)){
        data[,eachcol] = knngroupample[,eachcol]
        }
}

# 标准化(sum), 为多元统计做准备
normsum <- function(data_in){
    inputname = getinputname()
    datax <- data_in
    datax <- datax[,as.vector(inputname$sample)]
    datax <-sapply(datax, as.numeric)
    datax <- as.matrix(datax)
    #Sum <- apply(datax,2,sum,na.rm = TRUE)
    Sum<-apply(datax,2,function(x){t=x[!is.na(x)];sum(t[order(t)][ceiling(length(t)*0.1):floor(length(t)*0.9)])})
    for (i in 1:length(datax[1,])){
        datax[,i] <- datax[,i]/Sum[i]
    }
    if(dim(datax)[2]>1){
        data_in[,inputname$sample] = datax[,inputname$sample]
    }else{
        data_in[,inputname$sample] = datax
    }    
    return(data_in)
}

####存储数据
dataout = normsum(data)
write.table(dataout,file="normeddata_for_simca.xls",sep="\t",row.names=F,col.names=T,quote=FALSE)
write.xlsx(file ="normeddata_for_simca.xlsx",dataout,rowNames=FALSE,colNames=TRUE)
