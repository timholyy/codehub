  #setwd("C:\\Users\\qtong\\Documents")
  ##我的文档中放入1.txt   
  ##然后cmd中 Rscript 带路径的Rscript Normalized.R 加工作路径
  ##删掉了末尾的,check.names=F
  args <- commandArgs(T)
  path <- as.character(args[1])
  setwd(path)
  data <- read.table("1.txt",sep="\t",header=TRUE,check.names=F,quote = "")
  ID <- data[,1]
  data <-data[,-1]
  data <- as.matrix(data)
  data <- matrix(as.numeric(data),nrow=nrow(data),dimnames=list(rownames(data),colnames(data))) 
  data <- log2(data)
  Median <- apply(data, 2, median, na.rm=TRUE)
  for(i in 1:length(data[,1])){
    for(j in 1:length(data[1,])){
      data[i,j] <- 2^(data[i,j]/Median[j]*mean(Median, na.rm=TRUE))  #中位数校正
    }
  }
  data <- data.frame(ID,data,check.names=F)
   write.table(data,file="cluster.txt",sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)

