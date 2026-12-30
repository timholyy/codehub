library(stringr)
library(dplyr)
library(plyr)
library(pheatmap)

path<-getwd()
setwd(path)
groupvs <- read.table("groupvs.txt",header = F,sep = "\t",stringsAsFactors = F)
groupvs <- groupvs$V1
for(groupIndex in 1:length(groupvs)){
  groupCon <- groupvs[groupIndex]


##########FCcluster
clu <- read.table(paste0(path,"/",groupCon,"/clu.txt"),header = TRUE,sep = "\t",row.names=1,stringsAsFactors = F)
#cluK <- read.table(paste0(path,"/",groupCon,"/Kinase/clu_K.txt"),header = TRUE,sep = "\t",stringsAsFactors = F,row.names=1,comment.char="*")

row_height <- as.numeric(nrow(clu))
row_height<-row_height/13.66
colnames(clu)<-c("Proteome","Phosphorylated Proteome")

pheatmap(clu,cluster_cols = F,labels_col=c("Proteome","Phosphorylated Proteome"),show_rownames = F,show_colnames = T,angle_col = 45,width = 4,filename=str_c(groupCon,"/FCcluster.png"))
    
pheatmap(clu,cluster_cols = F,labels_col=c("Proteome","Phosphorylated Proteome"),show_rownames = F,show_colnames = T,angle_col = 45,width = 3,filename=str_c(groupCon,"/FCcluster.pdf"))

png(filename=str_c(groupCon,"/FCcluster_detail.png"), width = 40, height = row_height, units="cm", res=90)
pheatmap(clu,cluster_cols = F,labels_col=c("Proteome","Phosphorylated Proteome"),show_rownames = T,fontsize_row=3*ifelse(nrow(clu)>=8000,6000/nrow(clu),1),cellheight = 3 * ifelse(nrow(clu)>=8000,6000/nrow(clu),1),show_colnames = T,angle_col = 45)
dev.off()

pheatmap(clu,cluster_cols = F,labels_col=c("Proteome","Phosphorylated Proteome"),show_rownames = T,fontsize_row=1.5*ifelse(nrow(clu)>=8000,8000/nrow(clu),1),cellheight = 1.5*ifelse(nrow(clu)>=8000,8000/nrow(clu),1),show_colnames = T,angle_col = 45,filename=str_c(groupCon,"/FCcluster_detail.pdf"))


#########FCcluster_Kinase
if(file.exists(paste0(path,"/",groupCon,"/Kinase/clu_K.txt"))){
cluK <- read.table(paste0(path,"/",groupCon,"/Kinase/clu_K.txt"),header = TRUE,sep = "\t",stringsAsFactors = F,row.names=1,comment.char="*")
print(head(cluK))
row_height1 <- as.numeric(nrow(cluK))
row_height1<-row_height1/4.3
colnames(cluK)<-c("Kinases","Phosphorylated Kinases")
pheatmap(cluK,cluster_cols = F,labels_col=c("Kinases","Phosphorylated Kinases"),show_rownames = F,show_colnames = T,angle_col = 45,width = 4,filename=str_c(groupCon,"/Kinase/FCcluster_Kinase.png"))

pheatmap(cluK,cluster_cols = F,labels_col=c("Kinases","Phosphorylated Kinases"),show_rownames = F,show_colnames = T,angle_col = 45,width = 3,filename=str_c(groupCon,"/Kinase/FCcluster_Kinase.pdf"))

png(filename=str_c(groupCon,"/Kinase/FCcluster_Kinase_detail.png"), width = 40, height = row_height1, units="cm", res=90)
pheatmap(cluK,cluster_cols = F,labels_col=c("Kinases","Phosphorylated Kinases"),show_rownames = T,fontsize_row=5,cellheight = 5,show_colnames = T,angle_col = 45)
dev.off()

pheatmap(cluK,cluster_cols = F,labels_col=c("Kinases","Phosphorylated Kinases"),show_rownames = T,fontsize_row=5,cellheight = 5,show_colnames = T,angle_col = 45,filename=str_c(groupCon,"/Kinase/FCcluster_Kinase_detail.pdf"))
 }
}
