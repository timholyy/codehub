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
file <- "附件1.xlsx"

#Superclass
data1 <- read.xlsx(xlsxFile = file, sheet = 1, colNames = T,check.names = F)
#data2 <- read.xlsx(xlsxFile = file, sheet = 2, colNames = T,check.names = F)
data <- data1
data$SuperClass[is.na(data$SuperClass)] <- "Undefined"
data$SuperClass[data$SuperClass ==""] <- "Undefined"
data$SuperClass[data$SuperClass =="Not classified"] <- "Undefined"
data$SuperClass <- str_replace_all(data$SuperClass,";$","")
annoed_data <- data[!is.na(data$Name),]
annoed_data <- unique(select(annoed_data,Name,SuperClass))
pie <- str_split(annoed_data$SuperClass,";")
pie <- unlist(pie)
#pie[pie == "HMDB Not Available"] <- "HMDB or Cellular Locations Not Available"
#pie <- str_replace_all(pie," \\(predicted from logP\\)","")
pie <- table(pie) 
pie <- as.data.frame(pie)
pie <- pie[order(pie$Freq,decreasing = T),]
pie_out <- pie
colnames(pie_out) <- c("Superclass","NO. of identified metabolites")
write.table(pie_out,paste(piepath,"Superclass_pie.xls",sep =""),quote = FALSE,sep = "\t",row.names = F,col.names =T)

x <- pie$Fre
label <- as.vector(pie$pie)
percent<-round(100*x/sum(x),3)   #保留两位小数
percent <-paste(percent, "%", sep = "")  #将不同数据类型放在一起
label <- paste(label,percent)

pie(x, labels = label)

png(filename = paste(piepath,"Superclass_pie.png",sep =""),width = 20,height =15,units = "cm",res = 300)
par(mar=c(1, 2, 1, 20)+0.1,las=1,xpd=TRUE)
pie(x,labels = NA,clockwise = TRUE, col = colpalette,cex=0.6)
legend(0.9,0.6,label, cex =0.6,fill = colpalette,bty = "n",title = "Superclass",title.adj = 0)
dev.off()
pdf(file = paste(piepath,"Superclass_pie.pdf",sep =""),width = 20/2.54,height =15/2.54)
par(mar=c(1, 2, 1, 20)+0.1,las=1,xpd=TRUE)
pie(x,labels = NA,clockwise = TRUE, col = colpalette,cex=0.6)
legend(0.9,0.6,label, cex =0.6,fill = colpalette,bty = "n",title = "Superclass",title.adj = 0)
dev.off()


#Class 
data1 <- read.xlsx(xlsxFile = file, sheet = 1, colNames = T,check.names = F)
data2 <- read.xlsx(xlsxFile = file, sheet = 2, colNames = T,check.names = F)
data <- rbind(data1,data2)
data$Class[is.na(data$Class)] <- "Undefined"
data$Class[data$Class ==""] <- "Undefined"
data$Class <- str_replace_all(data$Class,";$","")
annoed_data <- data[!is.na(data$Name),]
annoed_data <- data[!is.na(data$Name),]
annoed_data <- unique(select(annoed_data,Name,Class))
pie <- str_split(annoed_data$Class,";")
pie <- unlist(pie)
pie <- table(pie) 
pie <- as.data.frame(pie)
pie <- pie[order(pie$Freq,decreasing = T),]
pie_out <- pie
colnames(pie_out) <- c("Class","NO. of identified metabolites")
write.table(pie_out,paste(piepath,"Class_pie.xls",sep =""),quote = FALSE,sep = "\t",row.names = F,col.names =T)

