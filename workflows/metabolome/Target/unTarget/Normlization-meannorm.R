library(reshape2) 
library(stringr)
library(dplyr)

args <- commandArgs(T) #
path <- as.character(args[1])
setwd(path)

data <- read.table("1.txt",sep="\t",header=TRUE,check.names=F,quote = "")
ID <- data [,1]
data <-data[,-1]
#¼ÆËã¾ùÖµ

sample_names <- colnames(data) %>% str_sub(1,-3) %>% unique()

sample_data <- sapply(sample_names, function(x){
  select(data, starts_with(x)) %>% rowMeans(na.rm=TRUE)
})
sample_data <- as.matrix(sample_data)
sample_data <- matrix(as.numeric(sample_data),nrow=nrow(sample_data),dimnames=list(rownames(sample_data),colnames(sample_data))) 
# for (m in 1:ncol(sample_data)){
# for(i in 1:length(sample_data[,1])){
# sample_data[i,1] <- log2((sample_data[i,1]/sum(sample_data[,1],na.rm =TRUE))*100)
# }
# }

Median <- apply(sample_data,2,median,na.rm = TRUE) 
for (m in 1:ncol(sample_data)){
  
for(i in 1:length(sample_data[,m])){
  sample_data[i,m] <- log2(sample_data[i,m]/Median[m])
}
}     
sample_data<- data.frame(ID,sample_data,check.names=F)
write.table(sample_data,file="zscore_mean.txt",sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)


