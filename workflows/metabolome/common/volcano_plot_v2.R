#***********************************************volcano plot***************************************#
#Rscript 1带路径的volcano_plot.R 2项目文件夹路径
library(stringr)
library(openxlsx)
library(ggplot2)
Args <- commandArgs(T) 
path <- as.character(Args[1])
fold <- 1
setwd(path)

colpalette <- c("#1d953f", "#102b6a", "#c77eb5", "#ffce7b", "#2585a6", "purple", 
"#e0861a", "#d71345", "#6b473c", "#78a355", "#fdb933", "#5e7c85", "#411445", "#c37e00", 
"#bed742", "#009ad6", "#9d9087", "#aa2116", "#225a1f", "#f3715c", "#7bbfea", "#dbce8f",
 "#f8aba6", "#778899", "#2F4F4F", "#2E8B57", "#8B6969", "#EE2C2C", "#6495ED", "#87CEEB", "#0000CD",
  "#63B8FF", "#006400", "#00FF7F", "#9400D3", "#FFAEB9", "#8B5A2B", "#FFFF00", "#BDB76B", "#FF1493")

print("/database/metabolome/code_Version2/Volcano/volcano_plot_v2.R")

file <- paste0(path,"/附件1_样本_定性.xlsx")
print(file)
sheetnames <- getSheetNames(file)
sheetnames <- sheetnames[grepl("_vs_",sheetnames)]
for(i in (1:length(sheetnames))){
    ggname <- sheetnames[i]
    vol_path <- paste0(path,"/报告及附件/附件2 Result/04. Difference Analysis/",ggname,"/")
    dir.create(vol_path,recursive = T,showWarnings = F)
    data <- read.xlsx(xlsxFile = file, sheet = sheetnames[i], colNames = T,check.names = F)
    #print(colnames(data))
    VolData <- data[,c("Name","Foldchange","pvalue","Class","VIP")]
    #VolData$updown <- ifelse(((VolData$Foldchange >fold|VolData$Foldchange<(1/fold)) & VolData$pvalue < 0.05),ifelse(VolData$Foldchange >fold,"up","down"),"No significant difference")
    VolData$updown <- ifelse(((VolData$Foldchange >fold|VolData$Foldchange<(1/fold)) & VolData$pvalue < 0.05),ifelse(VolData$Foldchange >fold,"up","down"),"No significant difference")
    VolData$updown <- ifelse(is.na(VolData$updown),"No significant difference",VolData$updown)
    VolData$Class[is.na(VolData$Class)]<- "Undefined"
    VolData$Class[VolData$Class== ""]<- "Undefined"
  	VolData$Class[VolData$Class =="Not classified"] <- "Undefined"
    VolData[VolData$updown == "No significant difference",]$Class <- "No significant difference"

    VolData$Class[is.na(VolData$Class)]<- "Undefined"
    VolData$Class[VolData$Class== ""]<- "Undefined"
    VolData[VolData$updown == "No significant difference",]$Class <- "No significant difference"
    
    datavol <- VolData[,]
    datavol$size <- as.numeric(ifelse(datavol$VIP >1 , '4','2'))
    #datavol$updown <- ifelse(((datavol$Fold.change >fold|datavol$Fold.change<(1/fold)) & datavol$`p-value` < 0.05),ifelse(datavol$Fold.change >fold,"up","down"),"No significant difference")
    datavol$updown <- factor(datavol$updown,levels = c("up","down","No significant difference"))
     print(head(datavol))
    xmax <- max(abs(log2(datavol$Foldchange)),na.rm =TRUE)
    ymax <- max(-log10(datavol$pvalue),na.rm =TRUE)
    name <- c(datavol$Class[datavol$Class!="No significant difference" & datavol$Class!="Undefined"]%>% unique() %>% sort,"Undefined","No significant difference")
    #name <- c("No significant difference",datavol$SuperClass[datavol$SuperClass!="No significant difference"]%>% unique() %>% sort)
    datavol$Class <- factor(datavol$Class,levels = name)
    
    colorss <- as.numeric(datavol$Class)
    uniq.cols <- unique(colpalette[colorss])
    uniq.cols[c((length(uniq.cols)-1),length(uniq.cols))] <- c("grey","black")
    #uniq.cols[length(uniq.cols)] <- rgb(220,220,220,maxColorValue=255,alpha = 80)
    #uniq.cols[1] <- "grey"
    sigdata <- subset(datavol, Class!="No significant difference" & Class!="Undefined" )
   
    if(length(unique(datavol$Class)) > 20){
      sup_width = length(unique(datavol$Class)) * 0.1
    }else sup_width = 0
	p1 <- ggplot(data=datavol,aes(x=log2(Foldchange), y =-log10(pvalue), colour= updown)) +
      scale_color_manual(values= c("red","blue","black"))+
      geom_point(shape = 1) + #,alpha =0.5
      xlim(c(-xmax-1,  xmax+1)) +
      theme_bw(base_size = 12) + #, base_family = "RMN"
      #geom_vline(xintercept=c(-log2(1.5),log2(1.5)),lty=2,col="grey",lwd=0.4)+
      geom_vline(xintercept=c(0),lty=2,col="grey",lwd=0.4)+
      geom_hline(yintercept = -log10(0.05),lty=2,col="grey",lwd=0.4)+
      theme(legend.position="right",
            panel.border = element_rect(size = 0.5),
            panel.grid=element_blank(),
            legend.title = element_text(color="black", size=9), 
            legend.text= element_text(color="black", size=8), 
            plot.title = element_text(hjust = 0.5,face="bold",size = 14),
            axis.ticks.length = unit(-0.15, 'cm'),
            axis.text.x = element_text(colour = "black",vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
            axis.text.y = element_text(colour = "black",hjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
            axis.title.x = element_text(color="black", size=13),
            axis.title.y = element_text(color="black", size=13))+
      labs(x=paste("log2 Fold change (",ggname,")",sep=""),y="-log10 p-value",title="Volcano Plot")
    
    ggsave(filename = paste0(vol_path,"Q350_Volcano_Plot.png"),p1, device = "png", width = 23, height = 16, units = "cm", dpi = 300)
    ggsave(filename = paste0(vol_path,"Q350_Volcano_Plot.pdf"),p1, device = "pdf", width = 23/2.54, height =16/2.54)
    p2 <- ggplot(data=datavol,aes(x=log2(Foldchange), y =-log10(pvalue), colour= Class)) +
      scale_color_manual(values= uniq.cols)+
      geom_point(shape = 1) + #,alpha =0.5
      geom_point(data = sigdata,
                 aes(x = log2(Foldchange), y = -log10(pvalue)),shape = 1)+
      xlim(c(-xmax-1,  xmax+1)) +
      theme_bw(base_size = 12) + #, base_family = "RMN"
      #geom_vline(xintercept=c(-log2(1.5),log2(1.5)),lty=2,col="grey",lwd=0.4)+
      geom_vline(xintercept=c(0),lty=2,col="grey",lwd=0.4)+
      geom_hline(yintercept = -log10(0.05),lty=2,col="grey",lwd=0.4)+
      theme(legend.position="right",
            panel.border = element_rect(size = 0.5),
            panel.grid=element_blank(),
            legend.title = element_text(color="black", size=9), 
            legend.text= element_text(color="black", size=8), #family = "RMN",
            plot.title = element_text(hjust = 0.5,face="bold",size = 14),
            axis.ticks.length = unit(-0.15, 'cm'),
            axis.text.x = element_text(colour = "black",vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
            axis.text.y = element_text(colour = "black",hjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
            axis.title.x = element_text(color="black", size=13),
            axis.title.y = element_text(color="black", size=13))+
      labs(x=paste("log2 Fold change (",ggname,")",sep=""),y="-log10 p-value",title="Volcano Plot")
    
    ggsave(filename = paste0(vol_path,"Q350_Volcano_Plot_class.png"),p2, device = "png", width = 23, height = 16, units = "cm", dpi = 300)
    ggsave(filename = paste0(vol_path,"Q350_Volcano_Plot_class.pdf"),p2, device = "pdf", width = 23/2.54, height = 16/2.54)
}
  

print("volcano progress over !!!!!!!!!!!!!!")






