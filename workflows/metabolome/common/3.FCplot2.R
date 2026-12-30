#***********************************************volcano plot***************************************#
#Rscript 1带路径的volcano_plot.R 2文件夹路径
library(stringr)
library(openxlsx)
library(ggplot2)
Args <- commandArgs(T) 
path <- as.character(Args[1])
setwd(path)
path <- getwd()
colpalette <- c("#1d953f", "#102b6a", "#c77eb5", "#ffce7b", "#2585a6", "purple", "#e0861a", "#d71345", "#6b473c", "#78a355", "#fdb933", "#5e7c85", "#411445", "#c37e00", "#bed742", "#009ad6", "#9d9087", "#aa2116", "#225a1f", "#f3715c", "#7bbfea", "#dbce8f", "#f8aba6", "#778899", "#2F4F4F", "#2E8B57", "#8B6969", "#EE2C2C", "#6495ED", "#87CEEB", "#0000CD", "#63B8FF", "#006400", "#00FF7F", "#9400D3", "#FFAEB9", "#8B5A2B", "#FFFF00", "#BDB76B", "#FF1493")
print("/database/metabolome/code_Version2/Extract/3.FCplot.R")
#ionlist <- c("pos","neg")
#for (s in 1:length(ionlist)){
  #ion <- ionlist[s]
 # if(ion == "pos")
  #  file <- "附件1_样本POS_定性.xlsx"  else if(ion == "neg")
 #     file <- "附件1_样本NEG_定性.xlsx" else
  file <- "附件1_样本_定性.xlsx"
        #print("PLEASE CHECK YOUR 'ion' INPUT")
    print(file)

    sheetnames <- getSheetNames(file)
    sheetnames <- sheetnames[grepl("_vs_",sheetnames)]
    if (length(sheetnames)  != 0 ){
      for(i in (1:length(sheetnames))){
        ggname <- sheetnames[i]
        FC_path <- paste0(path,"/报告及附件/附件2 Result/04. Difference Analysis/",ggname,"/")
        print(FC_path)
        dir.create(FC_path,recursive = T,showWarnings = F)
        data <- read.xlsx(xlsxFile = file, sheet = ggname, colNames = T,check.names = F)
        #FCdata <- data[!is.na(data$Name)&data$VIP >1 & data$pvalue <0.05,c("Name","Foldchange","Class")]
        FCdata <- data[!is.na(data$Name)& data$pvalue <0.05,c("Name","Foldchange","Class")]
        FCdata <- FCdata[!duplicated(FCdata$Name),]
        print(head(FCdata))
        if (nrow(FCdata) != 0) {
                 if (nrow(FCdata) < 50) {
                   autoh <- 20
                 } else {
                   autoh <- nrow(FCdata)*0.4+5
                 }
          
          FCdata$Class[is.na(FCdata$Class)] <- "Undefined"
          #FCdata$FC_length[FCdata$"Foldchange" >1] <- FCdata$"Foldchange"[FCdata$"Foldchange" >1]
          #FCdata$FC_length[FCdata$"Foldchange" <1] <- - 1/FCdata$"Foldchange"[FCdata$"Foldchange" <1]
          FCdata$FC_length <- log(FCdata$"Foldchange",2)
          FCdata <- FCdata[order(FCdata$FC_length),] 
          FCdata$Name <- factor(FCdata$Name,levels = FCdata$Name)
          FCdata$FC_colour[FCdata$"Foldchange">1 ] <- "up"
          FCdata$FC_colour[FCdata$"Foldchange"<1 ] <- "down"
          FCdata$FC_colour <- as.factor(FCdata$FC_colour)
          # if (max(nchar(as.vector(FCdata$Name))) < 40) {
          #   autow <- 30
          # } else {
          #   autow <- max(nchar(as.vector(FCdata$Name)))*1+20 
          # } 
          # 
          updata <- subset(FCdata,FC_colour == "up")
          downdata <- subset(FCdata,FC_colour == "down")
          # p1 <- ggplot(data = FCdata)+
          #   geom_bar(aes(y= FC_length,x =Name, fill = FC_colour),stat="identity")+
          #   scale_fill_manual(values= c("darkgreen","#C1121C"))+
          #   geom_text(data = updata,aes(x=Name,y=0,label=Name),hjust = 1,vjust=0.5)+
          #   geom_text(data = downdata,aes(x=Name,y=0,label=Name),hjust = 0,vjust=0.5)+
          #   coord_flip() +
          #   theme_bw()+
          #   theme(plot.margin=unit(c(3,3,3,3),'lines'),
          #         panel.grid.minor.y = element_blank(),
          #         panel.grid.major.y = element_blank(),
          #         panel.border = element_blank(),
          #         axis.line=element_line(size=0.2),
          #         axis.line.y=element_blank(),
          #         axis.text.y=element_blank(),
          #         axis.ticks.y=element_blank(),
          #         axis.text.x=element_text(colour="black",size = 10, hjust = 0.5,vjust = 1),
          #         axis.title.x=element_text(size = 10,face="bold"),
          #         axis.title.y=element_text(size = 10,face="bold"),
          #         plot.title = element_text(size = 15, hjust=0.5,face="bold"))+
          #   guides(fill = guide_legend(title =NULL,override.aes = list(size = 5)))+
          #   labs(y = "Fold Change",x="Diff Metabolites" )
          # ggsave(filename = paste(FC_path,ion,"_FC_plot.png",sep=""),p1, device = "png",width =autow, height = autoh, units = "cm", dpi = 300)
          # ggsave(filename = paste(FC_path,ion,"_FC_plot.pdf",sep=""),p1, device = "pdf",width = autow/2.54, height = autoh/2.54)
          # 
          if (identical(levels(FCdata$FC_colour),c('down','up'))){
            vol_col <- c("darkgreen","#C1121C")
          } else if (identical(levels(FCdata$FC_colour),c('down'))){
            vol_col <- c("darkgreen")
          } else {
            vol_col <- c("#C1121C")
          } 

          
          p1 <-  ggplot(data = FCdata)+
            geom_bar(aes(y= FC_length,x =Name, fill = FC_colour),stat="identity")+

            scale_fill_manual(values= vol_col)+
            geom_hline(yintercept=c(-1,1),lty=2,col="blue",lwd=0.4)+
            coord_flip() +
            theme_bw()+
            theme(
              panel.grid.minor.y = element_blank(),
              panel.grid.major.y = element_blank(),
              panel.border=element_rect(colour = "black", fill = NA),  #边框
              axis.line=element_line(size=0.2),
              axis.line.y=element_blank(),
              axis.ticks.length = unit(-0.15, 'cm'), 
              axis.ticks.y=element_blank(),
              axis.text.y=element_text(colour="black",size = 10,,vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
              axis.text.x=element_text(colour = "black",size = 10,vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
              axis.title.x=element_text(size = 10,face="bold"),
              axis.title.y=element_text(size = 10,face="bold"),
              plot.title = element_text(size = 15, hjust=0.5,face="bold"))+
            guides(fill = guide_legend(title =NULL,override.aes = list(size = 5)))+
            labs(y = "log2(FC)",x="Diff Metabolites" )
            
            #geom_hline(xintercept=c(-1,1),lty=2,col="blue",lwd=0.4)
          ggsave(filename = paste(FC_path,"Q350_FC_plot.png",sep=""),p1, device = "png",width =22, height = autoh, units = "cm", dpi = 300)
          ggsave(filename = paste(FC_path,"Q350_FC_plot.pdf",sep=""),p1, device = "pdf",width = 22/2.54, height = autoh/2.54)
          ###路镇宇注释   20201012 for less SupperClass
          ###FCdata_S <- FCdata[order(FCdata$Class),]
          ###FCdata_S$Class <- factor(FCdata_S$Class,levels = unique(FCdata_S$Class))
          ###FCdata_S$Name <- factor(FCdata_S$Name,levels = unique(FCdata_S$Name))
          ###FCdata_S$color = colpalette[as.numeric(FCdata_S$Class)]
          ###FCdata_S$color[FCdata_S$Class == "Undefined"] <- "grey"
          ###
          ####updata_S <- subset(FCdata_S,FC_colour == "up")
          ####downdata_S <- subset(FCdata_S,FC_colour == "down")
          ####uniq.cols_up <- unique(updata_S$color)
          ####uniq.cols_down <- unique(downdata_S$color)
          ###
          ###p2 <- ggplot(data = FCdata_S)+
          ###  geom_bar(aes(y= FC_length,x =Name, fill = FC_colour, colour = Class),stat="identity")+
          ###  scale_fill_manual(values= vol_col)+
          ###  scale_color_manual(values= rep("white",length(unique(FCdata_S$color))))+
          ###  coord_flip() +
          ###  theme_bw()+
          ###  theme(panel.grid.minor.y = element_blank(),
          ###        panel.grid.major.y = element_blank(),
          ###        panel.border=element_rect(colour = "black", fill = NA),  #边框
          ###        #panel.border = element_blank(),
          ###        axis.line=element_line(size=0.2),
          ###        axis.line.y=element_blank(),
          ###        #axis.text.y=element_blank(),
          ###        axis.ticks.y=element_blank(),
          ###        axis.ticks.length = unit(-0.15, 'cm'),
          ###        axis.text.y=element_text(colour = FCdata_S$color,vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
          ###        axis.text.x=element_text(colour = "black",vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
          ###        axis.title.x=element_text(size = 10,face="bold"),
          ###        axis.title.y=element_text(size = 10,face="bold"),
          ###        plot.title = element_text(size = 15, hjust=0.5,face="bold"))+
          ###  guides(fill = guide_legend(order=1,title = "updown"),colour = guide_legend(override.aes=list(colour = unique(FCdata_S$color),fill = "white"),order=2,ncol = 1))+
          ###  labs(y = "Fold Change",x="Diff Metabolites" )
          ###ggsave(filename = paste(FC_path,"Q350_FC_plot_Class.png",sep=""),p2, device = "png",width = 30, height = autoh, units = "cm", dpi = 300)
          ###ggsave(filename = paste(FC_path,"Q350_FC_plot_Class.pdf",sep=""),p2, device = "pdf",width = 30/2.54, height = autoh/2.54)

        }else{
          FC_path <- paste0(path,"/报告及附件/附件2 Result/04. Difference Analysis/",ggname,"/")
          dir.create(FC_path,recursive = T,showWarnings = F)
          cat("", file = paste0(FC_path,"Q350_no_diff.txt"))
        }
      }

    }else{
      FC_path <- paste0(path,"/报告及附件/附件2 Result/04. Difference Analysis/")
      dir.create(FC_path,recursive = T,showWarnings = F)
      cat("", file = paste0(FC_path,"all groups are oneway.txt"))
    }
# } for (s in 1:length(ionlist)){

# path_pack <- strsplit(getwd(),"/")
# unuse <- paste(path_pack[[1]][length(path_pack[[1]])-1],path_pack[[1]][length(path_pack[[1]])],sep = "/")
# project_path <- str_replace_all(getwd(),unuse,"")







