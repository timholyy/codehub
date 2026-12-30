args <- commandArgs(T)
path <- as.character(args[1])
setwd(path)
# Data Normalization
  #data <- read.table("data.csv",sep=",",header=TRUE,row.names=1)
  data <- read.table("1.txt",sep = "\t", fill = TRUE, quote = "", header = TRUE, row.names = 1,comment.char = "", check.names = F)
  data <- as.matrix(data)
# Sample normalization
# ***************************************************************************************************************************
# Normalization by sum  
  Sum <- apply(data,2,sum,na.rm = TRUE) 
  for (i in 1:length(data[1,])){
       data[,i] <- data[,i]/Sum[i]*1000
  }
  data <- cbind(rownames(data),data)
  colnames(data)[1] <- "ID"
  write.table(data,file="OUTNORM.txt",sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
  