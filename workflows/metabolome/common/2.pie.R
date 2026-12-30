Arg <- commandArgs(T)
path <- as.character(Arg[1])
print(path)
setwd(path)
library(openxlsx)
library(stringr)
suppressMessages(library(dplyr))
library(RColorBrewer)
print("/database/metabolome/code_Version2/Extract/2.pie.R")
colpalette <- c("#1d953f","#102b6a","#c77eb5", "#ffce7b", "#2585a6", "purple", "#e0861a", "#d71345", "#6b473c", "#78a355", "#fdb933", "#5e7c85", "#411445", "#c37e00", "#bed742","#009ad6","#9d9087","#aa2116","#225a1f","#f3715c","#7bbfea","#dbce8f","#f8aba6")
piepath <-paste0(getwd(),"/报告及附件/附件2 Result/02. Identified Metabolites_Stat/")
dir.create(piepath, recursive = T)
#file <- "附件1_样本_定性.xlsx"
#file <- "附件1.xlsx"
file <- "file11.xls"
#class
data1 <- read.csv(file,header=T,sep="\t",check.names=FALSE)
#data1 <- read.xlsx(xlsxFile = file, sheet = 1, colNames = T,check.names = F)
#data2 <- read.xlsx(xlsxFile = file, sheet = 2, colNames = T,check.names = F)
#data <- rbind(data1,data2)
data <- data1
#data$SuperClass[is.na(data$SuperClass)] <- "Undefined"
data$Class[is.na(data$Class)] <- "Undefined"
data$Class[data$Class ==""] <- "Undefined"
data$Class[data$Class =="Not classified"] <- "Undefined"
data$Class <- str_replace_all(data$Class,";$","")
data$Class <- str_replace_all(data$Class,"\n","")
data$Class <- str_replace_all(data$Class,"^M","")
annoed_data <- data[!is.na(data$Name),]
annoed_data <- unique(select(annoed_data,Name,Class))
pie <- str_split(annoed_data$Class,";")
pie <- unlist(pie)
#pie[pie == "HMDB Not Available"] <- "HMDB or Cellular Locations Not Available"
#pie <- str_replace_all(pie," \\(predicted from logP\\)","")
pie <- table(pie)
pie <- as.data.frame(pie)
pie <- pie[order(pie$Freq,decreasing = T),]
pie_out <- pie
colnames(pie_out) <- c("Class","NO. of identified metabolites")
print("give class_pie.xls")
write.table(pie_out,paste(piepath,"Class_bar.xls",sep =""),quote = FALSE,sep = "\t",row.names = F,col.names =T)

pie_pic = function(pie){
  # x= pie$Fre
  # percent = round(x*100/sum(x),3) # 保留两位小数
  # percent <-paste(percent, "%", sep = "")  #将不同数据类型放在一起
  class <- paste0(pie$pie,"")
  pie$class = class
  pie$class = factor(pie$class,levels=c(pie$class))
  #pie = pie[order(pie$Freq,decreasing=T),]

  library(ggplot2)
  # p = ggplot(pie,aes(x=factor(1),y=Freq,fill=class))
  # p = p + geom_bar(stat="identity",position = "fill")
  # p = p + coord_polar("y")+  labs(x=NULL,y=NULL,title="class")
  # p = p + theme(plot.title = element_text(hjust=0.5),panel.background = element_rect(fill="transparent"))
  # p = p + scale_x_discrete(breaks=NULL)+scale_y_discrete(labels=NULL,expand = c(0,0))
  # p = p+theme(legend.title=element_blank(),legend.text=element_text(size = 5))

  

  p = ggplot(pie,aes(x=class,y=Freq,fill="red"))+geom_bar(stat="identity")
  p = p+labs(x="Metabolite class",y="Metabolite No.",title=NULL)
  p = p + theme(axis.text.x = element_text(angle = 45,hjust = 1),legend.position = "none")
  p = p + geom_text(aes(label=Freq),vjust=-0.8,size=3)
  p = p+theme(panel.background=element_rect(fill='transparent', color='gray'))
  ggsave(paste0(piepath,"/Class_bar.pdf"),p,height = 6,width = 10)
  ggsave(paste0(piepath,"/Class_bar.png"),p,height = 6,width = 10)

}

pie_pic(pie)
#x <- pie$Fre
#label <- as.vector(pie$pie)
#percent<-round(100*x/sum(x),3)   #保留两位小数
#percent <-paste(percent, "%", sep = "")  #将不同数据类型放在一起
#label <- paste(label,percent)
#
#pie(x, labels = label)
#
#png(filename = paste(piepath,"Class_pie.png",sep =""),width = 20,height =15,units = "cm",res = 300)
#par(mar=c(1, 2, 1, 20)+0.1,las=1,xpd=TRUE)
#pie(x,labels = NA,clockwise = TRUE, col = colpalette,cex=0.6)
#legend(0.9,0.6,label, cex =0.6,fill = colpalette,bty = "n",title = "Class",title.adj = 0)
#dev.off()
#pdf(file = paste(piepath,"Class_pie.pdf",sep =""),width = 20/2.54,height =15/2.54)
#par(mar=c(1, 2, 1, 20)+0.1,las=1,xpd=TRUE)
#pie(x,labels = NA,clockwise = TRUE, col = colpalette,cex=0.6)
#legend(0.9,0.6,label, cex =0.6,fill = colpalette,bty = "n",title = "Class",title.adj = 0)
#dev.off()
#

##Class
#data1 <- read.xlsx(xlsxFile = file, sheet = 1, colNames = T,check.names = F)
##data2 <- read.xlsx(xlsxFile = file, sheet = 2, colNames = T,check.names = F)
##data <- rbind(data1,data2)
#data <- data1
#data$Class[is.na(data$Class)] <- "Undefined"
#data$Class[data$Class ==""] <- "Undefined"
#data$Class <- str_replace_all(data$Class,";$","")
#annoed_data <- data[!is.na(data$Name),]
##annoed_data <- data[!is.na(data[,1]),]
#annoed_data <- unique(select(annoed_data,Name,Class))
#pie <- str_split(annoed_data$Class,";")
#pie <- unlist(pie)
#pie <- table(pie)
#pie <- as.data.frame(pie)
#pie <- pie[order(pie$Freq,decreasing = T),]
#pie_out <- pie
#colnames(pie_out) <- c("Class","NO. of identified metabolites")
#write.table(pie_out,paste(piepath,"Class_pie.xls",sep =""),quote = FALSE,sep = "\t",row.names = F,col.names =T)

