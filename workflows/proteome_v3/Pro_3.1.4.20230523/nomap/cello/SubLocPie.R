library(plotrix)
library(RColorBrewer)
library(openxlsx)
args <- commandArgs(T)
path <- as.character(args[1])
mydis<-list.dirs(path)
#windowsFonts(HEL=windowsFont("Helvetica CE 55 Roman"),RMN=windowsFont("Times New Roman"), ARL=windowsFont("Arial")) 
sty<-createStyle(fontName = "Arial", fontSize = 10)
sty_center<-createStyle(halign="center",valign="center",wrapText=TRUE)
for (i in 1:length(mydis)) {
  resultpath<-paste(mydis[i],"/cello",sep = "")
  if(file.exists(resultpath)){
    wb <- createWorkbook() # 创建excel工作簿
    sheetname1<-"protein2Loc"
    sheetname2<-"Loc2proteins"
    da<-read.table(paste(resultpath,"/protein2Loc.txt",sep = ""), sep="\t",header=TRUE)
    colnames(da)<-c("Protein ID","SubLocations")
    data <- read.table(paste(resultpath,"/Loc2proteins.txt",sep = ""), sep="\t",header=TRUE,stringsAsFactors = F)
    data <- data[order(-data[,2]),]
    Count <- as.numeric(data[,2])
    Label <- paste(data[,1],data[,2],sep=",")
    tmpnum <- 0
    for(j in 1:length(Count)){
      if(Count[j]/sum(Count) < 0.05){
        tmpnum <- j
        break()
      }
    }
    if(tmpnum != 0){
      Count <- c(Count[1:(tmpnum-1)],sum(Count[tmpnum:length(Count)]))
      Label <- c(Label[1:(tmpnum-1)],paste("Others",sum(Count[tmpnum:length(Count)]),sep = ","))
    }
    colnames(data)<-c("SubLocation","Seqs_Num","Sequences")
    png(filename = paste(resultpath,"/Subcellular_Localization.png",sep = ""),width = 15,height = 12,units ="cm",bg="white",res=300)
    par(mar=c(4,10, 3, 10)+0.1,font.lab=2,font.axis=1,cex.lab=0.8,cex.axis=0.8)
    #lp <-pie3D(Count,radius=0.9,height=0.1,border=NA,labels=Label,labelcex=0.8,theta=0.9,col=brewer.pal(length(Count),"Set3") )
    pie3D(Count,radius=0.9,height=0.1,border=NA,labels=Label,labelcex=0.8,
          #labelpos=lp,
          theta=0.9,
          col=brewer.pal(length(Count),"Set3")
    )
    dev.off()
    pdf(paste(resultpath,"/Subcellular_Localization.pdf",sep = ""),width = 15,height = 12)
    par(mar=c(4,10, 3, 10)+0.1,font.lab=2,font.axis=1,cex.lab=0.8,cex.axis=0.8)
    #lp <-pie3D(Count,radius=0.9,height=0.1,border=NA,labels=Label,labelcex=0.8,theta=0.9,col=brewer.pal(length(Count),"Set3") )
    pie3D(Count,radius=0.9,height=0.1,border=NA,labels=Label,labelcex=0.8,
          #labelpos=lp,
          theta=0.9,
          col=brewer.pal(length(Count),"Set3")
    )
    dev.off()
    addWorksheet(wb, sheet=sheetname1,gridLines = TRUE)
    addWorksheet(wb, sheet=sheetname2,gridLines = TRUE)
    addStyle(wb,sheet = sheetname1,sty,rows = 1:(nrow(da)+1),cols = 1:2, gridExpand = TRUE)
    addStyle(wb,sheet = sheetname1,sty_center,rows = 1,cols = 1:2, gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheet = sheetname2,sty,rows = 1:(nrow(data)+1),cols = 1:3, gridExpand = TRUE)
    addStyle(wb,sheet = sheetname2,sty_center,rows = 1,cols = 1:3, gridExpand = TRUE,stack=TRUE)
    setColWidths(wb, sheet=sheetname1, cols =1:2, widths = 12)
    setColWidths(wb, sheet=sheetname2, cols =1:3, widths = 12)
    writeData(wb,sheet=sheetname1,da,colNames=TRUE,rowNames=FALSE)
    writeData(wb,sheet=sheetname2,data,colNames=TRUE,rowNames=FALSE)
    saveWorkbook(wb,paste(resultpath,"/Subcellular_Localization.xlsx",sep=""),overwrite =TRUE)
  }
}

