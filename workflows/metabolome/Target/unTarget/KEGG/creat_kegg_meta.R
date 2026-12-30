library(rJava)
library(xlsxjars)
library(xlsx)

rgs <- commandArgs(T)
rgs <- as.character(rgs)
path <- paste("C:\\Users\\apt\\Documents\\kegg\\",rgs,sep="")
setwd(path)

dataframe1 <- read.table("query2map.txt", sep = "\t", fill = TRUE, quote = "", header = T,comment.char = "")
maxcol1 <- ncol(dataframe1)
dataframe2 <- read.table("map2query.txt", sep = "\t", fill = TRUE, quote = "",header = T,comment.char = "")
maxcol2 <- ncol(dataframe2)
dataframe2 <- dataframe2[order(-dataframe2[,7]),]
dataframe3 <- read.table("query.cpd", sep = "\t", fill = TRUE, quote = "", header = FALSE,col.names =c("Metabolite","C_ID"),comment.char = "")
maxcol3 <- ncol(dataframe3)
#colnames(dataframe3, do.NULL = TRUE, prefix = c("Map_ID","Map_Name","Seqs","Seqs_Num","URL"))
#maxcol3 <- ncol(dataframe3)
if (file.exists("Enrichment.txt")) {
  dataframe4 <- read.table("Enrichment.txt", sep = "\t", fill = TRUE, quote = "", header = TRUE,comment.char = "")
  dataframe4 <- dataframe4[order(dataframe4[,12]),]
  dataframe4 <- dataframe4[order(dataframe4[,11]),]
  names(dataframe4)[c(3,4,11,12)] <- c("Map_ID","Map.Name","Over_Under","P value")
  maxrow4 <- nrow(subset(dataframe4,dataframe4$`P value`<0.05 & dataframe4$Over_Under=="over")) + 1
  maxcol4 <- ncol(dataframe4)
}

wb <- createWorkbook()
sheet1 <- createSheet(wb, sheetName = "query2map")
setColumnWidth(sheet1,1,30)
setColumnWidth(sheet1,4,11)
sheet2 <- createSheet(wb, sheetName = "map2query")
setColumnWidth(sheet2,1,39)
setColumnWidth(sheet2,2,42)
setColumnWidth(sheet2,4,50)
sheet3 <- createSheet(wb, sheetName = "IDmapping")
setColumnWidth(sheet3,2,50)
#sheet3 <- createSheet(wb, sheetName = "TopMapStat")
#setColumnWidth(sheet3,2,50)
addDataFrame(dataframe1, sheet1, col.names = TRUE, row.names = FALSE)
addDataFrame(dataframe2, sheet2, col.names = TRUE, row.names = FALSE)
addDataFrame(dataframe3, sheet3, col.names = TRUE, row.names = FALSE)
#addDataFrame(dataframe3, sheet3, col.names = TRUE, row.names = FALSE)

title_cell_style <- CellStyle(wb, font = Font(wb,isBold = TRUE))
color_cell_style <- CellStyle(wb, fill = Fill(foregroundColor = "yellow2"))

first_row1 <- getRows(sheet1,rowIndex = 1)
first_row2 <- getRows(sheet2,rowIndex = 1)
first_row3 <- getRows(sheet3,rowIndex = 1)
#first_row3 <- getRows(sheet3,rowIndex = 1)

for (i in 1:maxcol1) {
  title_cell <- getCells(first_row1)[[i]]
  setCellStyle(title_cell,title_cell_style)
}
for (i in 1:maxcol2) {
  title_cell <- getCells(first_row2)[[i]]
  setCellStyle(title_cell,title_cell_style)
  
}
for (i in 1:maxcol3) {
  title_cell <- getCells(first_row3)[[i]]
  setCellStyle(title_cell,title_cell_style)  
}
#for (i in 1:maxcol3) {
#  title_cell <- getCells(first_row3)[[i]]
#  setCellStyle(title_cell,title_cell_style)  
#}
if (file.exists("Enrichment.txt")) {
  sheet4 <- createSheet(wb, sheetName = "Enrichment")
  addDataFrame(dataframe4, sheet4, col.names = TRUE, row.names = FALSE)
  setColumnWidth(sheet4,1,39)
  setColumnWidth(sheet4,2,42)
  setColumnWidth(sheet4,4,55)
  setColumnWidth(sheet4,13,10)
  first_row4 <- getRows(sheet4,rowIndex = 1)
  for (i in 1:maxcol4) {
    title_cell <- getCells(first_row4)[[i]]
    setCellStyle(title_cell,title_cell_style)
  }
  
  if (maxrow4 > 1) {
	rows <- getRows(sheet4,rowIndex = 1:maxrow4)
  
	c <- seq(12+maxcol4,maxrow4*maxcol4,maxcol4)
	d <- seq(11+maxcol4,maxrow4*maxcol4,maxcol4)
	e <- seq(4+maxcol4,maxrow4*maxcol4,maxcol4)
  
	style_cell <- function(n){
		cell <- getCells(rows)[[n]]
		setCellStyle(cell,color_cell_style)
	}
	temp1 <- lapply(c, style_cell)
	temp2 <- lapply(d, style_cell)
	temp3 <- lapply(e, style_cell)
  }
}
saveWorkbook(wb, "kegg.xlsx")
