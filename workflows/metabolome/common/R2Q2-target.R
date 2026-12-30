#参数1：路径 
#本代码默认出第一组，与folders.txt顺序一致
Arg <- commandArgs(T)
path <- as.character(Arg[1])
print(path)
setwd(path)
# 
# 
# path <- "E:/03.20-P20190100072四川农业大学_猪肠道内容物样本16S代谢多组学联合分析/统计分析"
# setwd(path)

library(openxlsx)
library(stringr)
library(dplyr)
options(stringsAsFactors = FALSE)
#输出格式设置
stytitle <- createStyle(fontSize = 10, fontName = "Times New Roman",textDecoration = "bold", fgFill = "#CCCCCC",halign="center",valign="center")
sty_center<-createStyle(halign="center",valign="center",fontName = "Times New Roman", fontSize = 10, border = "TopBottom", borderColour = "black",borderStyle = "medium")


# 读入数据

dataN <-read.xlsx(xlsxFile ="R2 Q2.xlsx")
#dataP <-read.xlsx(xlsxFile ="R2 Q2-POS.xlsx")
colnames(dataN)[7] <- "Group"
#colnames(dataP)[7] <- "Group"
#dataN$Polarity <- c(rep("neg",nrow(dataN)))
#dataP$Polarity <- c(rep("pos",nrow(dataN)))


#tablePCA <- rbind(dataP[1,],dataN[1,],dataP[3,],dataN[3,])
tablePCA <- rbind(dataN[1,],dataN[4,])
tablePCA <- tablePCA[,c(7,2,4)]
tablePCA$A <- as.numeric(tablePCA$A)
wb1 <- createWorkbook()
addWorksheet(wb1, sheet = "PCA" ,gridLines = TRUE, zoom = 120)
#addStyle(wb1,sheet = "PCA",sty,cols = 1:(ncol(tablePCA)+1),rows = 1:(nrow(tablePCA)+1),gridExpand = TRUE)
addStyle(wb1, sheet="PCA", sty_center,cols =1:ncol(tablePCA),rows =(1:nrow(tablePCA)+1),gridExpand = TRUE)
addStyle(wb1,sheet = "PCA",stytitle,cols =1:ncol(tablePCA),rows =1,gridExpand = TRUE)
writeData(wb1,sheet = "PCA",tablePCA ,colNames=TRUE,rowNames=FALSE)
setColWidths(wb1, sheet = "PCA", cols= 1:ncol(tablePCA), widths = c(nchar(tablePCA[3,1])+4,10,10))
saveWorkbook(wb1,"pic_PCA.xlsx",overwrite =TRUE)

if (dataN[5,1] != "PCA"){

#tablePLSDA <- rbind(dataP[4,],dataN[4,])
# tablePLSDA <- dataN[4,]
# tablePLSDA <- tablePLSDA[,c(7,2:6)]
# tablePLSDA$A <- as.numeric(tablePLSDA$A)
# tablePLSDA$N <- as.numeric(tablePLSDA$N)
# tablePLSDA$`R2Y(cum)` <- as.numeric(tablePLSDA$`R2Y(cum)`)
# tablePLSDA$`Q2(cum)` <- as.numeric(tablePLSDA$`Q2(cum)`)
# wb2 <- createWorkbook()
# addWorksheet(wb2, sheet = "PLS-DA" ,gridLines = TRUE,zoom = 120)
# addStyle(wb2, sheet="PLS-DA", sty_center,cols =1:ncol(tablePLSDA),rows =1:(nrow(tablePLSDA)+1),gridExpand = TRUE)
# addStyle(wb2,sheet = "PLS-DA",stytitle,cols =1:ncol(tablePLSDA),rows =1,gridExpand = TRUE)
# writeData(wb2,sheet = "PLS-DA",tablePLSDA ,colNames=TRUE,rowNames=FALSE)
# setColWidths(wb2, sheet = "PLS-DA", cols= 1:ncol(tablePLSDA), widths = c(nchar(tablePLSDA[1,1])+4,8,6,10,10,10))
# saveWorkbook(wb2,"pic_PLSDA.xlsx",overwrite =TRUE)

#tableOPLSDA <- rbind(dataP[5,],dataN[5,])
tableOPLSDA <- dataN[5,]
tableOPLSDA <- tableOPLSDA[,c(7,2:6)]
tableOPLSDA$N <- as.numeric(tableOPLSDA$N)
tableOPLSDA$`R2Y(cum)` <- as.numeric(tableOPLSDA$`R2Y(cum)`)
tableOPLSDA$`Q2(cum)` <- as.numeric(tableOPLSDA$`Q2(cum)`)
wb2 <- createWorkbook()
addWorksheet(wb2, sheet = "OPLS-DA" ,gridLines = TRUE,zoom = 120)
addStyle(wb2, sheet="OPLS-DA", sty_center,cols =1:ncol(tableOPLSDA),rows =1:(nrow(tableOPLSDA)+1),gridExpand = TRUE)
addStyle(wb2,sheet = "OPLS-DA",stytitle,cols =1:ncol(tableOPLSDA),rows =1,gridExpand = TRUE)
writeData(wb2,sheet = "OPLS-DA",tableOPLSDA ,colNames=TRUE,rowNames=FALSE)
setColWidths(wb2, sheet = "OPLS-DA", cols= 1:ncol(tableOPLSDA), widths = c(nchar(tableOPLSDA[1,1])+4,8,6,10,10,10))
saveWorkbook(wb2,"pic_OPLSDA.xlsx",overwrite =TRUE)
}

print("r2q2 over!!!")