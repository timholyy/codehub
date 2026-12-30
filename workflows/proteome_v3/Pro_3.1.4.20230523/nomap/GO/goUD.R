library(openxlsx)
library(dplyr)

createdir <- function(x){
  if(!dir.exists(x))
    dir.create(x)
  return(x)
}
dif <- read.table("../1.txt",header=T,sep="\t",fill=TRUE,quote = "",encoding='UTF-8',stringsAsFactors = F,check.names=F)
createdir(paste0(getwd(),"/up/"))
createdir(paste0(getwd(),"/down/"))
if(("up" %in% dif[,2]|"down" %in% dif[,2]) == FALSE){
  write.table(dif[which(dif[,2] > 1),1], file = paste0(getwd(),"/up/diff_list.txt"), col.names = F, row.names = F, quote = F)
  write.table(dif[which(dif[,2] > 1),], file = paste0(getwd(),"/up/1.txt"), col.names = T, row.names = F, quote = F)
  write.table(dif[which(dif[,2] < 1),1], file = paste0(getwd(),"/down/diff_list.txt"), col.names = F, row.names = F, quote = F)
  write.table(dif[which(dif[,2] < 1),], file = paste0(getwd(),"/down/1.txt"), col.names = T, row.names = F, quote = F)
}else{
  dif1 <- dif[which(dif[,3] == "-"),]
  dif2 <- dif[!(dif[,3] == "-"),]
  
  dif3 <- rbind(dif2[which(dif2[,2] > 1),],dif1[which(dif1[,2] == "up"),])
  dif4 <- rbind(dif2[which(dif2[,2] < 1),],dif1[which(dif1[,2] == "down"),])
  write.table(dif3[,1], file = paste0(getwd(),"/up/diff_list.txt"), col.names = F, row.names = F, quote = F)
  write.table(dif3, file = paste0(getwd(),"/up/1.txt"), col.names = T, row.names = F, quote = F)
  write.table(dif4[,1], file = paste0(getwd(),"/down/diff_list.txt"), col.names = F, row.names = F, quote = F)
  write.table(dif4, file = paste0(getwd(),"/down/1.txt"), col.names = T, row.names = F, quote = F)
  
}


