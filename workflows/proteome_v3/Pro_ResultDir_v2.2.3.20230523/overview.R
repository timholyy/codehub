library(actuar)
library(TeachingDemos) 
library(openxlsx)
library(dplyr)

args <- commandArgs(T)
#参数 1.路径 2.项目名称 3脚本所在路径
path <- as.character(args[1])
setwd(path)
projectname <- as.character(args[2])
script_path <- as.character(args[3])
type <- as.character(args[4])

#读取需要的文件1.XXX.annot(GO的注释文件) 2.all2map.txt(KEGG的注释文件) 3.protein2Loc.txt 亚细胞定位的注释文件 4.domain_result domain的注释文件
annot_go <- read.table(paste0(path, "/", projectname, ".annot"), header = FALSE, sep = "\t", quote = "", stringsAsFactors = FALSE)
colnames(annot_go)[1] <- c("Protein")

#筛选出各个蛋白所包含的GO注释信息（也就是直接注释到的GO信息）
protein2go <- plyr::ddply(annot_go, "Protein", function(x){
  tmp <- arrange(x, V4)
  paste0(paste0(tmp$V2, "(", tmp$V4, ":", tmp$V3, ")"), collapse = ";")
})


annot_kegg <- read.table("all2map.txt", header = TRUE, sep = "\t", quote = "", stringsAsFactors = FALSE) %>% filter(! Map_ID == "") %>% unique()
colnames(annot_kegg)[1] <- c("Protein")

#筛选出各个蛋白所包含的KEGG注释信息
protein2ko <- plyr::ddply(annot_kegg, "Protein", function(x){
  paste0(unique(paste0(x[,2], "(", x$Name, ")")), collapse = ";")
})
protein2map <- plyr::ddply(annot_kegg, "Protein", function(x){
  paste0(paste0(x$Map_ID, "(", x$Map_Name, ")"), collapse = ";")
})

#各个蛋白含的cello信息
protein2Loc <- read.table("protein2Loc.txt", header = TRUE, sep = "\t", quote = "", stringsAsFactors = FALSE) %>% unique()
colnames(protein2Loc)[1] <- c("Protein")

#各个蛋白含的domain信息
annot_domain <- read.table("domain_result", header = FALSE, sep = "\t", fill=TRUE, quote = "", stringsAsFactors = FALSE) %>% unique()
colnames(annot_domain)[1] <- c("Protein")
protein2domain <- plyr::ddply(annot_domain, "Protein", function(x){
  paste0(unique(paste0(x$V5, "(", x$V6, ")")), collapse = ";")
})

#需要的函数
#1. 在创建的excel中添加sheet，输出添加的表格的wb
creatsheets <- function(wb,sheetname,setwidths,totalrow,totalcol){
  sty<-createStyle(fontName = "Arial", fontSize = 10)
  sty_center<-createStyle(halign="center",valign="center",wrapText=TRUE)
  addWorksheet(wb, sheetname,gridLines = TRUE)
  addStyle(wb, sheet=sheetname, sty, rows = 1:(totalrow+1), cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheet=sheetname, sty_center, rows = 1, cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  setRowHeights(wb, sheet=sheetname, rows=1, heights=38.25)
  setColWidths(wb,sheet = sheetname,cols =1:totalcol ,widths = setwidths)
}

#2.提取相应的蛋白list所对应的信息（如GO, kegg等）
extract_information <- function(pro_list, data){
  result <- c()
  for (i in 1:length(pro_list)) {
    if(pro_list[i] %in% data[,1]){
      result <- c(result, data[which(data[,1] == pro_list[i]),2])
    }else{
      result <- c(result, "")
    }
  }
  return(result)
}

#3.磷酸化itraq或者TMT提取相应的蛋白list所对应的信息（如GO, kegg等）
extract.information <- function(pro_list, data){
  result <- c()
  for (i in 1:length(pro_list)) {
    information <- extract_information(unlist(pro_list[i]), data)
    if(sum(information == "") == length(information)){
      result <- c(result, "")
    }else{
      information <- paste0(information, collapse = "|")
      if(nchar(information) >= 32000)
        information <- substr(as.character(information),1,32000)
      result <- c(result, information)
    }
  }
  return(result)
}

#设置表头为白色
text_color <- createStyle(fontColour = "#FFFFFF")
#设置自动换行
wrapText.header <- createStyle(halign="center",valign="center",wrapText = TRUE)
#设置表头说明中的单元格方框
border <- createStyle(border = "TopBottomLeftRight", borderColour = "#0A0A0A", borderStyle = "thin")

#读取附件2或者3，然后将附件1的数据添加到附件2或者3中
resultfile <- list.files(path = paste0(path, "/报告及附件/1项目鉴定总览/"), pattern = "xlsx")
wb <- loadWorkbook(file = paste0(path, "/报告及附件/1项目鉴定总览/", resultfile[1])) # 创建总表格excel工作簿
#将居中的都改掉
for (i in 1:length(getStyles(wb))) {
  b <- getStyles(wb)[[i]]
  b$wrapText <- FALSE
  b$halign <- NULL
  b$valign <- NULL
}
sheetnames <- names(wb)



#获得附件1所在文件夹的文件
files <- list.files(path = paste0(path, "/质谱鉴定和定量结果/"), pattern = "xlsx")

#1.读取脚本路径的表头说明文件
if(type != "ol"){
  if(nchar(type) >=2 & substr(type, 2, 2) == "l"){
    head_description <- read.table(paste0(script_path, "/modification_labelfree/Header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)
    xfile <- dir(pattern = "txt")
    filename <- xfile[grep("Sites",xfile,fixed = F)]
    if(grepl("\\(", filename)){
      type.m <- sub(" \\(.+$","",filename)
    }else{
      type.m <- sub("Sites.txt","",filename)
    }

    head_description[18,1] <- sub("Phospho \\(STY\\)", type.m, head_description[18,1])
    head_description[19,1] <- sub("Phospho \\(STY\\)", type.m, head_description[19,1])
  }
  if(nchar(type) == 3 & substr(type, 3, 3) == "l"){
    head_description <- read.table(paste0(script_path, "/modification_labelfree/Peaks_Header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)
    xfile <- dir(pattern = "txt")
    filename <- xfile[grep("Sites",xfile,fixed = F)]
    if(grepl("\\(", filename)){
      type.m <- sub(" \\(.+$","",filename)
    }else{
      type.m <- sub("Sites.txt","",filename)
    }

    head_description[18,1] <- sub("Phospho \\(STY\\)", type.m, head_description[18,1])
    head_description[19,1] <- sub("Phospho \\(STY\\)", type.m, head_description[19,1])
  }
}
if(type == "ol")
  head_description <- read.table(paste0(script_path, "/modification_labelfree/Peaks_Header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)

if(type %in% c("pi", "pt", "ai", "at"))
  head_description <- read.table(paste0(script_path, "/itraqOrtmt_modification/Phospho/Header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)
if(type == "l")
  head_description <- read.table(paste0(script_path, "/labelfree/protein_header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)
if(type == "i")
  head_description <- read.table(paste0(script_path, "/iTRAQOrTMT/protein_header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)
if(type %in% c("d"))
  head_description <- read.table(paste0(script_path, "/DIA/protein_header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)
if(type == "pd")
  head_description <- read.table(paste0(script_path, "/DIA_modification/protein_header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)
if(type %in% c("d","ol")){
  setwidths = c(34,24,34)
}else if(nchar(type) == 3 & substr(type, 3, 3) == "l"){
  setwidths = c(34,24,34)
}else{
  setwidths = c(34,24,34,34)
}
beizhu <- head_description[nrow(head_description),1]
head_description <- head_description[-nrow(head_description),]
sheetname <- ifelse(nchar(type) == 2, "表头说明", "蛋白鉴定与差异分析表头说明")

#在项目鉴定总览的表格中添加表头说明
creatsheets(wb, sheetname = sheetname, setwidths = setwidths, totalrow = nrow(head_description), totalcol = ncol(head_description))
addStyle(wb, sheet = sheetname, text_color, rows = 1, cols = 1:ncol(head_description), gridExpand = TRUE,stack=TRUE)
addStyle(wb, sheet = sheetname, createStyle(fgFill="#575757"), rows = 1, cols = 1:ncol(head_description), gridExpand = TRUE,stack=TRUE)
addStyle(wb, sheet = sheetname, createStyle(fgFill="#D6D6D6"), rows = 2:nrow(head_description), cols = c(1,3), gridExpand = TRUE,stack=TRUE)
addStyle(wb, sheet = sheetname, wrapText.header, rows = 2:nrow(head_description), cols = 1:ncol(head_description), gridExpand = TRUE,stack=TRUE)
addStyle(wb, sheet = sheetname, border, rows = 1:nrow(head_description), cols = 1:ncol(head_description), gridExpand = TRUE,stack=TRUE)
writeData(wb, sheet = sheetname,head_description,colNames=FALSE,rowNames=FALSE)
mergeCells(wb, sheet = sheetname, cols = 1:ncol(head_description), rows = (nrow(head_description) + 1))
setRowHeights(wb, sheet = sheetname, rows = (nrow(head_description) + 1), heights = 25)
writeData(wb, sheet = sheetname,beizhu, startCol = 1, startRow = (nrow(head_description) + 1),colNames=FALSE,rowNames=FALSE)

#读取附件1
rb <- loadWorkbook(file = paste0(path, "/质谱鉴定和定量结果/", files[1]))
sh <- read.xlsx(rb, sheet = 1, ,startRow = 1,colNames = TRUE,rowNames = FALSE, skipEmptyRows = TRUE,skipEmptyCols = TRUE, 
                rows = NULL, cols = NULL, check.names = FALSE, namedRegion = NULL, na.strings = "NA", fillMergedCells = FALSE)
colnames(sh) <- c(gsub("\\."," ",colnames(sh)))
if("calc  pI" %in% colnames(sh))
  colnames(sh)[grep("calc  pI", colnames(sh))] <- "calc. pI"
#获取表头标色的固定列
fixlength <- read.table('fixlength.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)[1,1]
#没加注释时的长度
beforelength <- ncol(sh)

if(type %in% c("pi", "pt", "ai", "at")){
  pnames <- apply(sh, 1 , function(x){return(strsplit(x[3], '; ')[[1]])})
}else if(type == "pd"){
  pnames <- sh[,9]
}else{
  pnames <- sh[,1]
}

sh <- data.frame(sh, "GO annotations" = extract_information(pnames, protein2go), "KO(Name)" = extract_information(pnames, protein2ko),
                 Pathways = extract_information(pnames, protein2map), "Subcellular localization" = extract_information(pnames, protein2Loc),
                 Domain = extract_information(pnames, protein2domain), stringsAsFactors = FALSE, check.names = FALSE)



sheetname <- ifelse(nchar(type) == 2|nchar(type) == 3, "鉴定总览", "蛋白鉴定总览")
creatsheets(wb, sheetname = sheetname, setwidths = c(rep(12,ncol(sh))), totalrow = nrow(sh), totalcol = ncol(sh))
addStyle(wb, sheet = sheetname, text_color, rows = 1, cols = 1:ncol(sh), gridExpand = TRUE,stack=TRUE)
addStyle(wb,sheetname,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
addStyle(wb,sheetname,createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):(beforelength - 1), gridExpand = TRUE,stack=TRUE)
if(type == "d"){
  addStyle(wb,sheetname,createStyle(fgFill = "#4682B4"), rows = 1, cols = beforelength, gridExpand = TRUE,stack=TRUE)
}else{
  addStyle(wb,sheetname,createStyle(fgFill = "#528B8B"), rows = 1, cols = beforelength, gridExpand = TRUE,stack=TRUE)
}
addStyle(wb,sheetname,createStyle(fgFill = "#A0522D"), rows = 1, cols = (beforelength + 1):ncol(sh), gridExpand = TRUE,stack=TRUE)
writeData(wb, sheet=sheetname,sh,colNames=TRUE,rowNames=FALSE)
worksheetOrder(wb) <- c(length(names(wb))-1,length(names(wb)),1:(length(names(wb))-2))

#给每一个ppi中做了module分析的每个module中的蛋白做一些注释（包括GO,KEGG,CELLO,...）
if(type %in% c("pi", "pt", "ai", "at")){
  sh_ppi <- read.table("protein.txt",header = TRUE,sep = '\t',quote = "",stringsAsFactors = FALSE,check.names = FALSE)
  sh_ppi <- data.frame(sh_ppi[,1:ifelse(ncol(sh_ppi)==13,4,ifelse(ncol(sh_ppi)==13, 3, 1))], "GO annotations" = extract_information(sh_ppi[,1], protein2go), 
                       "KO(Name)" = extract_information(sh_ppi[,1], protein2ko), Pathways = extract_information(sh_ppi[,1], protein2map), "Subcellular localization" = extract_information(sh_ppi[,1], protein2Loc),
                       Domain = extract_information(sh_ppi[,1], protein2domain), stringsAsFactors = FALSE, check.names = FALSE)
  colnames(sh_ppi)[1] <- "Protein"
}else{
  col.pro <- ifelse(type %in% c("pi", "pt", "ai", "at"), 3, 1)
  if(colnames(sh)[col.pro+3] == "function"){
    sh_ppi <- data.frame(Protein = pnames, sh[,c(col.pro+1, col.pro+2, col.pro+3, (ncol(sh) - 4):ncol(sh))], stringsAsFactors = FALSE, check.names = FALSE) %>% unique()
  }else if(colnames(sh)[col.pro+1] == "Protein Name"){
    sh_ppi <- data.frame(Protein = pnames, sh[,c(col.pro+1, col.pro+2, (ncol(sh) - 4):ncol(sh))], stringsAsFactors = FALSE, check.names = FALSE) %>% unique()
  }else{
    sh_ppi <- data.frame(Protein = pnames, sh[,(ncol(sh) - 4):ncol(sh)], stringsAsFactors = FALSE, check.names = FALSE) %>% unique()
  }
}

#排除一些蛋白名跟基因名不一致的蛋白
sh_ppi <- dplyr::distinct(sh_ppi, Protein, .keep_all = TRUE)
rownames(sh_ppi) <- sh_ppi[,1]
dif_dirs <- list.dirs(path, recursive = FALSE)
for(dif_dir in dif_dirs){
  if(dir.exists(paste0(dif_dir, "/ppi"))){
    if(file.exists(paste0(dif_dir, "/ppi/Module_ppi.png"))){
      wb_cluster <- createWorkbook()
      for (cluster_file in list.files(paste0(dif_dir, "/ppi"))) {
        if(grepl('Cluster_\\d+\\.txt',cluster_file)){
          sheetname <- sub("\\.txt","",cluster_file)
          cluster_list <- read.table(paste0(dif_dir, "/ppi/", cluster_file),header = FALSE,sep = "\t",stringsAsFactors = FALSE)[,1]
          a <- c()
          for (one in cluster_list) {
            a <- c(a, strsplit(one, ';')[[1]])
          }
          result_cluster <- sh_ppi[a,]
          creatsheets(wb_cluster, sheetname, rep(12,ncol(result_cluster)), nrow(result_cluster), ncol(result_cluster))
          writeData(wb_cluster, sheetname, result_cluster,startCol = 1,startRow = 1,colNames = TRUE,rowNames = FALSE)
        }
      }
      saveWorkbook(wb_cluster, paste0(dif_dir, "/ppi/Cluster.xlsx"), overwrite =TRUE)
    }
  }
}

#移除变量
remove(rb,sh,sh_ppi,pnames)

sty<-createStyle(fontName = "Arial", fontSize = 10)
sty_center<-createStyle(halign="center",valign="center",wrapText=TRUE)
#在附件2或者3中添加相应的注释信息
for (name in sheetnames) {
  sh <- read.xlsx(wb, sheet = name,startRow = 1,colNames = TRUE,rowNames = FALSE, skipEmptyRows = TRUE,skipEmptyCols = TRUE, 
                  rows = NULL, cols = NULL, check.names = FALSE, namedRegion = NULL, na.strings = "NA", fillMergedCells = FALSE)
  if(type %in% c("pi", "pt", "ai", "at")){
    pnames <- apply(sh, 1 , function(x){return(strsplit(x[3], '; ')[[1]])})
    result <- data.frame("GO annotations" = extract.information(pnames, protein2go), "KO(Name)" = extract.information(pnames, protein2ko),
                       Pathways = extract.information(pnames, protein2map), "Subcellular localization" = extract.information(pnames, protein2Loc),
                       Domain = extract.information(pnames, protein2domain), stringsAsFactors = FALSE, check.names = FALSE)
  }else if(type == "pd"){
  pnames <- sh[,9]
  result <- data.frame("GO annotations" = extract.information(pnames, protein2go), "KO(Name)" = extract.information(pnames, protein2ko),
                       Pathways = extract.information(pnames, protein2map), "Subcellular localization" = extract.information(pnames, protein2Loc),
                       Domain = extract.information(pnames, protein2domain), stringsAsFactors = FALSE, check.names = FALSE)
  }
  else{
    pnames <- sh[,1]
    result <- data.frame("GO annotations" = extract_information(pnames, protein2go), "KO(Name)" = extract_information(pnames, protein2ko),
                       Pathways = extract_information(pnames, protein2map), "Subcellular localization" = extract_information(pnames, protein2Loc),
                       Domain = extract_information(pnames, protein2domain), stringsAsFactors = FALSE, check.names = FALSE)
  }
  totalcol <- ncol(sh) + ncol(result)
  addStyle(wb, sheet=name, sty, rows = 1:(nrow(sh)+1), cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheet=name, sty_center, rows = 1, cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheet = name, text_color, rows = 1, cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  setColWidths(wb,sheet = name,cols =(ncol(sh) + 1):totalcol ,widths = 12)
  addStyle(wb,name,createStyle(fgFill = "#575757"), rows = 1, cols = 1:ncol(sh), gridExpand = TRUE,stack=TRUE)
  addStyle(wb,name,createStyle(fgFill = "#A0522D"), rows = 1, cols = (ncol(sh) + 1):totalcol, gridExpand = TRUE,stack=TRUE)
  #addStyle(wb,name,createStyle(wrapText = FALSE), rows = 2:(nrow(sh)+1), cols = 1:totalcol, gridExpand = TRUE,stack=FALSE)
  writeData(wb, sheet = name, result, startCol = (ncol(sh) + 1), startRow = 1, colNames = TRUE, rowNames = FALSE)
  remove(sh, result)
}

#如果是labelfree和itraq,添加peptide表
if(nchar(type) == 1){
  if(type == "l")
    pepheader <- read.table(paste0(script_path, "/labelfree/peptide_header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)
  if(type == "i")
    pepheader <- read.table(paste0(script_path, "/iTRAQOrTMT/peptide_header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)
  if(type == "d")
    pepheader <- read.table(paste0(script_path, "/DIA/peptide_header_description.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = T)
  #在项目鉴定总览的表格中添加表头说明
  creatsheets(wb, sheetname = '肽段鉴定表头说明', setwidths = setwidths, totalrow = nrow(pepheader), totalcol = ncol(head_description))
  addStyle(wb, sheet = '肽段鉴定表头说明', text_color, rows = 1, cols = 1:ncol(pepheader), gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheet = '肽段鉴定表头说明', createStyle(fgFill="#575757"), rows = 1, cols = 1:ncol(pepheader), gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheet = '肽段鉴定表头说明', createStyle(fgFill="#D6D6D6"), rows = 2:nrow(pepheader), cols = c(1,3), gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheet = '肽段鉴定表头说明', wrapText.header, rows = 2:nrow(pepheader), cols = 1:ncol(pepheader), gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheet = '肽段鉴定表头说明', border, rows = 1:nrow(pepheader), cols = 1:ncol(pepheader), gridExpand = TRUE,stack=TRUE)
  writeData(wb, sheet = '肽段鉴定表头说明',pepheader,colNames=FALSE,rowNames=FALSE)
  
  rb <- loadWorkbook(file = paste0(path, "/质谱鉴定和定量结果/", files[2]))
  sh <- read.xlsx(rb, sheet = 1, ,startRow = 1,colNames = TRUE,rowNames = FALSE, skipEmptyRows = TRUE,skipEmptyCols = TRUE, 
                  rows = NULL, cols = NULL, check.names = FALSE, namedRegion = NULL, na.strings = "NA", fillMergedCells = FALSE)
  colnames(sh) <- c(gsub("\\."," ",colnames(sh)))
  if("calc  pI" %in% colnames(sh))
    colnames(sh)[grep("calc  pI", colnames(sh))] <- "calc. pI"
  samples <- read.table(paste0(path, "/samples.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "",fill = FALSE)
  #fixnum <- ifelse(type == "l", grep("^Score$",colnames(sh)), grep("^Missed Cleavages$",colnames(sh)))
  fixnum <- grep(samples[1,2], colnames(sh)) -1
  creatsheets(wb, sheetname = "肽段鉴定总览", setwidths = c(rep(12,ncol(sh))), totalrow = nrow(sh), totalcol = ncol(sh))
  addStyle(wb, sheet = "肽段鉴定总览", text_color, rows = 1, cols = 1:ncol(sh), gridExpand = TRUE,stack=TRUE)
  addStyle(wb,"肽段鉴定总览",createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixnum, gridExpand = TRUE,stack=TRUE)
  addStyle(wb,"肽段鉴定总览",createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixnum+1):ncol(sh), gridExpand = TRUE,stack=TRUE)
  writeData(wb, sheet="肽段鉴定总览",sh,colNames=TRUE,rowNames=FALSE)
}
# 保存相应的excel
saveWorkbook(wb, paste0(path, "/报告及附件/1项目鉴定总览/", resultfile[1]), overwrite =TRUE)

