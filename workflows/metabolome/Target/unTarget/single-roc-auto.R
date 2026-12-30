library(pROC)
library(openxlsx)
library(stringr)
Arg <- commandArgs(T)
file <- as.character(Arg[1])  #file为非靶差异代谢物附件1
ion <- as.character(Arg[2])   #pos/neg
path <- as.character(Arg[3])
print(path)
setwd(path)

windowsFonts(RMN=windowsFont("Times New Roman"))

sheetname <- getSheetNames(file)

for(i in (1:length(sheetname))){
  print(sheetname[i])
  data <- openxlsx::read.xlsx(file, sheet = i,rowNames = F,colNames = T, na.string = 0)
  data <- subset(data, data$description!="")
  tab <- str_split_fixed(sheetname[i], "_vs_", 2)
  dat <- data[,c(grep(paste("^", tab[1], "-\\d+$", sep=""), colnames(data)),
                 grep(paste("^", tab[2], "-\\d+$", sep=""), colnames(data)))]
  rownames(dat) <- data$description
  
  rdata <- as.data.frame(t(dat))
  for(m in 1:ncol(rdata)){
    rdata[,m] <- as.numeric(rdata[,m])
  }
  
  rdata$g <- rownames(rdata) %>% str_remove("-\\d+$") %>% factor(labels = c(1,0))
  max_name_width <- as.numeric(max(nchar(colnames(rdata))))
  if (max_name_width > 30){
    pic_width <- 1/3*max_name_width
  }else{
    pic_width <- 15
  }
  
  folder <- gsub("\\|", "_", sheetname[i])
  dir.create(folder)
  ROC_Path <- paste(folder, ion, sep = "/")
  dir.create(ROC_Path)
  
  for(k in 1:(ncol(rdata)-1)){
    filename <- colnames(rdata)[k] %>% str_replace_all("/", "_") %>% str_replace_all(":", " ")
    png(paste(ROC_Path,paste0(filename, ".png"), sep = "/"), width = pic_width, height = pic_width, units = "cm", res = 300)
    plot.roc(rdata$g, rdata[, k],
             percent=F, legacy.axes=T,
             print.auc=T, print.auc.x=.50, print.auc.y=.50, print.auc.cex=0.8,
             col="black", print.auc.col="black",
             print.thres=F, print.thres.col="black",
             main=colnames(rdata)[k], font.main=1, cex.main=1.2,
             font.lab=1, cex.lab=1,
             cex.axis=0.7, tcl=-0.3,
             mgp = c(1.2, 0.5, 0))  #坐标轴标题、刻度值和轴线与绘图边框的距离
    dev.off()
  }
}
