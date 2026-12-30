library(actuar)
library(TeachingDemos)
#windowsFonts(ARL=windowsFont("Arial"))
library(openxlsx)
library(dplyr)
library(ggplot2)
library(gtable)
library(grid)
library(cowplot)
library(RColorBrewer)
suppressMessages(library(foreach))
suppressMessages(library(doSNOW))
suppressMessages(library(doParallel))
library(xml2)
library(httr)
library(jsonlite)
library(rvest)
library(RCurl)
library(stringr)
library(getopt)
library(readxl)
library(RSQLite)
library(Mfuzz)

spec <- matrix(
  c("input.path",  "i", 1, "character", "路径,必填",
    "fc", "f", 2, "double",  "差异倍数（不填默认是1.2）",
    "database",  "d", 2, "character",  "数据库（不填默认是uniprot，填e代表emsenmble数据库，填n代表自建库），如果是uniprot不填就好了",
    "type", "t", 1, "character", "pho代表磷酸化，ace代表乙酰化",
    "sig",  "s", 2, "character",  "填A代表用sigA计算p值，填B代表用sigB计算p值，不填就是t.test",
    "IS", "b", 2, "integer", "填1代表是有内标，不填就是没有",
    "help",   "h", 0, "logical",  "This is Help!"),
  byrow=TRUE, ncol=5)
opt <- getopt(spec=spec)
if ( !is.null(opt$help) || is.null(opt$input.path)) {
  cat(getopt(spec, usage=TRUE))
  q(status=1)
}

path <- opt$input.path
#path <- "/database/qzhou/P20210803816-SX2/1/"
setwd(path)

fc <- ifelse(is.null(opt$fc), 1.2, opt$fc)
database <- ifelse(is.null(opt$database), "uniprot", opt$database)
type <- ifelse(opt$type == "pho", "Phospho", "Acetyl")
IS <- ifelse(is.null(opt$IS), FALSE, TRUE)

args <- commandArgs()
script.path <- gsub("(--file=)|(ItraqOrtmt_modification_pipline_v2.1.2.210118.R)","",args[4])

# 获取相应的输入文件（两个excel文件）
xfile <- dir(pattern = "xlsx")
pro <- xfile[grep("(protein)|(Protein)",xfile,fixed = F)]
pep <- xfile[grep("(peptide)|(Peptide)",xfile,fixed = F)]

# 需要的一些函数和全局参数
# ****************************************************************************************************************************
# 需要创建的文件夹，并返回变量
createdir <- function(x){
  if(!dir.exists(x))
    dir.create(x)
  return(x)
}

## 定义组合函数
ggplot2.two_y_axis <- function(g1, g2) {
  g1 <- ggplotGrob(g1)
  g2 <- ggplotGrob(g2)
  # Get the location of the plot panel in g1.
  # These are used later when transformed elements of g2 are put back into g1
  pp <- c(subset(g1$layout, name == 'panel-1-1', se = t:r))
  # Overlap panel for second plot on that of the first plot
  a <- g2$grobs[[which(g2$layout$name == 'panel')]]
  a$children[[1]]$children[[1]][["x"]] <- unit(0, 'npc')
  a$children[[1]]$children[[1]][["y"]] <- unit(0, 'npc')
  a$children[[1]]$children[[1]][["width"]] <- unit(0, 'npc')
  a$children[[1]]$children[[1]][["height"]] <- unit(0, 'npc')
  g1 <- gtable_add_grob(g1, a, pp$t, pp$l, pp$b, pp$l)
  # Taken from the cowplot package:
  # https://github.com/wilkelab/cowplot/blob/master/R/switch_axis.R 
  hinvert_title_grob <- function(grob){
    # Swap the widths
    widths <- grob$widths
    grob$widths[1] <- widths[3]
    grob$widths[3] <- widths[1]
    grob$vp[[1]]$layout$widths[1] <- widths[3]
    grob$vp[[1]]$layout$widths[3] <- widths[1]
    
    # Fix the justification
    grob$children[[1]]$hjust <- 1 - grob$children[[1]]$hjust 
    grob$children[[1]]$vjust <- 1 - grob$children[[1]]$vjust 
    grob$children[[1]]$x <- unit(1, 'npc') - grob$children[[1]]$x
    grob
  }
  # Get the y axis title from g2
  index <- which(g2$layout$name == 'ylab-l') # Which grob contains the y axis title?
  ylab <- g2$grobs[[index]]        # Extract that grob
  ylab <- hinvert_title_grob(ylab)     # Swap margins and fix justifications
  # Put the transformed label on the right side of g1
  g1 <- gtable_add_cols(g1, g2$widths[g2$layout[index, ]$l], pp$r)
  g1 <- gtable_add_grob(g1, ylab, pp$t, pp$r + 1, pp$b, pp$r + 1, clip = 'off', name = 'ylab-r')
  # Get the y axis from g2 (axis line, tick marks, and tick mark labels)
  index <- which(g2$layout$name == 'axis-l')  # Which grob
  yaxis <- g2$grobs[[index]]          # Extract the grob
  # First, move the axis line to the left
  yaxis$children[[1]]$x <- unit.c(unit(0, 'npc'), unit(0, 'npc'))
  # Second, swap tick marks and tick mark labels
  ticks <- yaxis$children[[2]]
  ticks$widths <- rev(ticks$widths)
  ticks$grobs <- rev(ticks$grobs)
  # Third, move the tick marks
  ticks$grobs[[1]]$x <- ticks$grobs[[1]]$x - unit(1, 'npc') + unit(3, 'pt')
  # Fourth, swap margins and fix justifications for the tick mark labels
  ticks$grobs[[2]] <- hinvert_title_grob(ticks$grobs[[2]])
  # Fifth, put ticks back into yaxis
  yaxis$children[[2]] <- ticks
  # Put the transformed yaxis on the right side of g1
  g1 <- gtable_add_cols(g1, g2$widths[g2$layout[index, ]$l], pp$r)
  g1 <- gtable_add_grob(g1, yaxis, pp$t, pp$r + 1, pp$b, pp$r + 1, clip = 'off', name = 'axis-r')
  grid.newpage()
  grid.draw(g1)
}

# 格式的一些变量 
sty<-createStyle(fontName = "Arial", fontSize = 10)
sty_center<-createStyle(halign="center",valign="center",wrapText=TRUE)

# 在创建的excel中添加sheet，输出添加的表格的wb 
creatsheets <- function(wb,sheetname,setwidths,totalrow,totalcol){
  addWorksheet(wb, sheetname,gridLines = TRUE)
  addStyle(wb, sheet=sheetname, sty, rows = 1:(totalrow+1), cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheet=sheetname, sty_center, rows = 1, cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  setRowHeights(wb, sheet=sheetname, rows=1, heights=38.25)
  setColWidths(wb,sheet = sheetname,cols =1:totalcol ,widths = setwidths)
}

# 创建相应的路径
path_excel <- createdir(paste0(getwd(),"/质谱鉴定和定量结果/"))
path <- createdir(paste0(getwd(),"/Evaluation/"))
path_vol <- createdir(paste0(path,"/VolcanoPlot/"))

# 读取标记名对应的样品名
samples<-read.table('samples.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)
if(ncol(samples) != 3){
  print("samples.txt need three columns!")  # 如果不是三列，就会停止
  stop()
}

# 处理protein和peptide的 excel文件, 提取磷酸化的位点肽段蛋白，形成附件1
# *****************************************************************************************************************************************************
# 读取excel的protein文件
Proteins<-read_excel(pro,sheet = "Proteins",col_names = TRUE) %>% as.data.frame()

new_protein <- data.frame(Accession = Proteins$Accession, Description = Proteins$Description, Coverage = Proteins$`Coverage [%]`, 
                          "Unique Peptides" = Proteins$`# Unique Peptides`, Peptides = Proteins$`# Peptides`, PSMs = Proteins$`# PSMs`,
                          AAs = Proteins$`# AAs`, "MW [kDa]" = Proteins$`MW [kDa]`, "calc. pI" = Proteins$`calc. pI`, 
                          Modifications = Proteins$Modifications,stringsAsFactors = FALSE, check.names = FALSE)

#uniprot数据库进行查库增加蛋白名称和基因名, ensemble数据库增加蛋白名称和基因名
protein_name <- c()
genename<-c()
func <- c()
if(database == "uniprot"){
  for (i in 1:nrow(Proteins)) {
    F1 <- Proteins$Description[i]  # 提取FastaHeaders中的第一个
    Fnum <- regexpr(".+OS=",F1,perl = TRUE)
    protein_name <- c(protein_name,substr(F1,Fnum,Fnum+attr(Fnum,"match.length")-5))
    if(grepl("GN=", F1, fixed = TRUE)){
      d<-regexpr("GN=.+ PE=",F1,perl = TRUE)
      genename<-c(genename,substr(F1,d+3,d+attr(d,"match.length")-5))
    }else{
      genename<-c(genename,"")
    }
  }
  #提取function 
  myfuntions <- data.frame(Protein = "uniprotid", func = "function", stringsAsFactors = F)
  con <- dbConnect(SQLite(), "/database/uniprot/uniprot.db")
  for (p in new_protein[,1]) {
    res <- dbSendQuery(con, paste0("SELECT * FROM uniprot WHERE Entry='", p, "'"))
    a <- dbFetch(res)
    dbClearResult(res)
    if(nrow(a) == 0){
      oneresult <- data.frame(Protein = p, func = "", stringsAsFactors = F)
    }else{
      oneresult <- data.frame(Protein = p, func = a$Function, stringsAsFactors = F)
    }
    myfuntions <- rbind(myfuntions,oneresult)
  }
  dbDisconnect(con)
  myfuntions <- myfuntions[-1,]
  new_protein <- data.frame(Accession = new_protein[,1],"Protein Name" = protein_name,"Gene Name" = genename,Function = myfuntions[,2],
                            new_protein[,2:ncol(new_protein)],stringsAsFactors=FALSE,check.names=F)
}else if(database == "e"){
  for (i in 1:nrow(Proteins)) {
    F1 <- Proteins$Description[i]  # 提取FastaHeaders中的第一个
    if(grepl("description:",F1,fixed = TRUE)){
      Fnum<-regexpr("description:.+",F1,perl = TRUE)
      protein_name <- c(protein_name, sub(" \\[.+$","",substr(F1,Fnum+12, Fnum+attr(Fnum,"match.length")),perl=TRUE))
      if(grepl("gene_symbol:",F1,fixed = TRUE)){
        d<-regexpr("gene_symbol:.+? description",F1,perl = TRUE)
        genename<-c(genename,sub(" description:","",substr(F1,d+12, d+attr(d,"match.length")),perl=TRUE))
      }else{
        genename<-c(genename,"")
      }
    }else{
      protein_name <- c(protein_name, "")
      if(grepl("gene_symbol:",F1,fixed = TRUE)){
        d<-regexpr("gene_symbol:.+",F1,perl = TRUE)
        genename<-c(genename, sub(";.+$","",substr(F1,d+12, d+attr(d,"match.length")),perl=TRUE))
      }else{
        genename<-c(genename,"")
      }
    }
  }
  new_protein <- data.frame(Accession = apply(new_protein, 1, function(x){return(strsplit(x[1],"\\.")[[1]][1])}),"Protein Name" = protein_name,"Gene Name" = genename,
                            new_protein[,2:ncol(new_protein)],stringsAsFactors=FALSE,check.names=F)
}
rownames(new_protein) <- new_protein$Accession
#生成每个蛋白的蛋白名等注释信息
write.table(new_protein,'protein.txt',sep = '\t',quote = FALSE,col.names = TRUE,row.names = FALSE)

#读取excel的peptides文件
peptide<-read_excel(pep,sheet = 1,col_names = TRUE) %>% as.data.frame()
peptide <- subset(peptide, grepl(type, Modifications)&peptide$`Ions Score (by Search Engine): Mascot` != 0)


#返回protein group的蛋白信息的函数 
return.pn <- function(x, type = "Protein Name"){
  a <- new_protein[strsplit(x[1],"; ")[[1]], type]
  a[is.na(a)] <- ""
  if(TRUE %in% (a != "")){
    a <- paste0(a,collapse = ";")
  }else{
    a <- ""
  }
  if(nchar(a)>32000)
    a <- substr(a, 1, 32000)
  return(a)
}
pros <- subset(peptide, select=c("Master Protein Accessions"))
if(database == "uniprot"){
  result <- data.frame("Protein Names" = apply(pros, 1, return.pn), "Gene Names" = apply(pros, 1, return.pn, type = "Gene Name"), 
                       Functions = apply(pros, 1, return.pn, type = "Function"), Descriptions = apply(pros, 1, return.pn, type = "Description"),
                       stringsAsFactors = FALSE, check.names = FALSE)
}else if(database == "e"){
  peptide$"Master Protein Accessions" <- apply(pros, 1, function(x){
    a <- strsplit(x[1],"; ")[[1]]
    b <- sub("\\.\\d+$", "", a)
    return(paste0(b, collapse = "; "))
  })
  pros <- subset(peptide, select=c("Master Protein Accessions"))
  peptide$"Positions in Master Proteins" <- gsub("\\.\\d+ "," ",peptide$"Positions in Master Proteins" )
  peptide$"Modifications in Master Proteins" <- gsub("\\.\\d+ "," ",peptide$"Modifications in Master Proteins" )
  result <- data.frame("Protein Names" = apply(pros, 1, return.pn), "Gene Names" = apply(pros, 1, return.pn, type = "Gene Name"), 
                       Descriptions = apply(pros, 1, return.pn, type = "Description"),stringsAsFactors = FALSE, check.names = FALSE)
}else{
  result <- data.frame(Descriptions = apply(pros, 1, return.pn, type = "Description"),stringsAsFactors = FALSE, check.names = FALSE)
}

if(IS){
  for(i in 1:length(which(samples[,2] == "IS"))){
    old.quant <- peptide[,samples[grep(sub("IS-","",samples[which(samples[,2] == "IS")[i],3]),samples[,1]),1]]
    for (j in 1:ncol(old.quant)) {
      old.quant[,j] <- old.quant[,j]/peptide[,samples[which(samples[,2] == "IS")[i],1]]
    }
    peptide[,samples[grep(sub("IS-","",samples[which(samples[,2] == "IS")[i],3]),samples[,1]),1]] <- old.quant
  }
  samples <- samples[-which(samples[,2] == "IS"),]
}else{
  quant.value <- peptide[,samples[,1]]
  total.sum <- apply(quant.value, 1, sum)
  quant.value <- quant.value/total.sum 
  normal.media <- apply(quant.value,2,median,na.rm=TRUE)
  for (i in 1:ncol(quant.value)) {
    quant.value[,i] <- quant.value[,i]/normal.media[i]
  }
  peptide[,samples[,1]] <- quant.value
}

peptide.temp <- data.frame(Sequence=peptide$"Annotated Sequence", PSMs=peptide$`# PSMs`, "Protein Group Accessions"=peptide$"Master Protein Accessions",
                           result,Modifications=peptide$Modifications, "Positions in Proteins"=peptide$"Positions in Master Proteins",
                           "Modifications in Proteins"=peptide$"Modifications in Master Proteins", "Missed Cleavages"=peptide$`# Missed Cleavages`,
                           IonScore=peptide$`Ions Score (by Search Engine): Mascot`,"MH+ [Da]"=peptide$`Theo. MH+ [Da]`,
                           "ΔM [ppm]"=peptide$`DeltaM [ppm] (by Search Engine): Mascot`,peptide[,samples[,1]],
                           stringsAsFactors = FALSE,check.names = FALSE)
colnames(peptide.temp)[(ncol(peptide.temp)-nrow(samples)+1):ncol(peptide.temp)] <- samples[,2]

pros <- subset(peptide.temp, select=c("Protein Group Accessions"))

fixlength <- ncol(peptide.temp)-nrow(samples)
#将定量值之前的长度写入文本文件中，以便进行后续 概述_鉴定与定量总览.xlsx中鉴定总览的sheet的标色
write.table(fixlength,"fixlength.txt",row.names=F,col.names=F,quote=F)

# 定量的数值
Quant <- peptide.temp[,(fixlength+1):ncol(peptide.temp)]

#计算样品间相关系数
if(IS){corQuant<-na.omit(Quant)}else{corQuant<-log2(na.omit(Quant))}
corsamples<-cor(corQuant,use = "everything",method = "pearson")
colnames(corsamples)<-sub("Intensity ","",colnames(corsamples))
rownames(corsamples)<-sub("Intensity ","",rownames(corsamples))
write.csv(corsamples,file = "样品间相关系数.csv",row.names=TRUE,quote = FALSE)

#各个样品组
group <- levels(as.factor(samples[,3]))

#在附件1中添加是不是定量还是定性的
#判断每个样品组大于一半通道有值算为定量到的(去并集后),得到一个定量到的修饰位点，修饰肽段，修饰蛋白的data.frame
has_value <- c() #筛选有值的 
for (i in 1:length(group)) {
  Quant.g <- Quant[,samples[which(samples[,3] == group[i]),2]]
  if(!is.data.frame(Quant.g))
    Quant.g <- as.data.frame(Quant.g)
  flag <- which(apply(Quant.g, 1, function(x){ifelse(sum(!is.na(x))>(length(x)/2),TRUE,FALSE)})==TRUE)
  has_value <- union(has_value,flag)
}
for(i in 1:nrow(peptide.temp)){
  peptide.temp$"Identified or Quantified peptide"[i] <- ifelse(i %in% has_value, "Quantified", "Identified")
}

wb<-createWorkbook()
setwidths <- c(rep(15,fixlength),rep(12,ncol(peptide.temp)-fixlength))
creatsheets(wb,"sheet1",setwidths,nrow(peptide.temp),ncol(peptide.temp))
addStyle(wb,"sheet1",createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
addStyle(wb,"sheet1",createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):(ncol(peptide.temp) - 1), gridExpand = TRUE,stack=TRUE)
addStyle(wb,"sheet1",createStyle(fgFill = "#528B8B"), rows = 1, cols = ncol(peptide.temp), gridExpand = TRUE,stack=TRUE)
addStyle(wb, "sheet1", createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(peptide.temp), gridExpand = TRUE,stack=TRUE)
writeData(wb, sheet="sheet1",peptide.temp,colNames=TRUE,rowNames=FALSE)
saveWorkbook(wb,paste(path_excel,"附件1_修饰肽段鉴定列表.xlsx",sep=""),overwrite =TRUE)

all.list <- unlist(apply(pros, 1, function(x){return(strsplit(x[1],"; ")[[1]])})) %>% unique()
write.table(all.list,"all_list.txt",row.names=F,col.names=F,quote=F)

#mfuzz
a <- samples
a$V3 <- factor(a$V3, levels = unique(a$V3))
mfuzz.data <- c(1:nrow(peptide.temp))
if(length(levels(a$V3)) >= 3){
  for (g in levels(a$V3)) {
    if(nrow(a[a[,3] == g,]) > 1){
    mfuzz.data <- data.frame(mfuzz.data, apply(peptide.temp[,a[which(a[,3] == g),2]], 1, mean, na.rm = TRUE))
    }else{
      mfuzz.data <- data.frame(mfuzz.data, peptide.temp[,a[which(a[,3] == g),2]])  
    }
  }
  mfuzz.data <- mfuzz.data[,-1]
  colnames(mfuzz.data) <- levels(a$V3)
  IDs <- c()
  for (j in 1:nrow(peptide.temp)) {
    IDs[j]<-paste(j, strsplit(peptide.temp$`Protein Group Accessions`[j],"; ")[[1]][1],substr(peptide.temp[j,1],5,nchar(peptide.temp[j,1])-4),peptide.temp$Modifications[j], peptide.temp[, (ncol(peptide.temp)-4)], sep = "|")
  }
  rownames(mfuzz.data) <- IDs
  mfuzz.data <- as.matrix(mfuzz.data)
  mfuzz.data <- new("ExpressionSet",exprs = mfuzz.data)
  mfuzz.r <- filter.NA(mfuzz.data, thres=0.5)
  mfuzz.f <-  fill.NA(mfuzz.r,mode="mean")
  tmp <- filter.std(mfuzz.f,min.std=0)
  mfuzz.s <- standardise(tmp)
  cl <- mfuzz(mfuzz.s,c=9,m=1.25)
  
  wb <- createWorkbook()
  mfuzz.cluster <- data.frame(a = rownames(mfuzz.data), stringsAsFactors = FALSE)
  for (i in 1:9) {
    cluster.num <- names(cl$cluster[cl$cluster == i])
    mfuzz.cluster <- data.frame(mfuzz.cluster, cluster = c(cluster.num, rep(NA, nrow(mfuzz.cluster) - length(cluster.num))), stringsAsFactors = FALSE, 
                                check.names = FALSE)
    colnames(mfuzz.cluster)[i+1] <- paste0("Cluster ", as.character(i))
  }
  mfuzz.cluster <- mfuzz.cluster[,-1]
  creatsheets(wb,"Cluster",15,nrow(mfuzz.cluster),ncol(mfuzz.cluster))
  writeData(wb,sheet="Cluster",mfuzz.cluster,colNames=TRUE,rowNames=FALSE)
  saveWorkbook(wb,paste0(path,'Mfuzz.cluster.xlsx'),overwrite =TRUE)
  
  png(filename = paste0(path,'mfuzz.png'),width = 30,height = 30, units = "cm", res = 300)
  mfuzz.plot2(mfuzz.s,cl=cl,mfrow=c(3,3),time.labels=levels(a$V3),xlab="",x11=FALSE)
  dev.off()
  pdf(file = paste0(path,'mfuzz.pdf'),width = 10,height = 10)
  mfuzz.plot2(mfuzz.s,cl=cl,mfrow=c(3,3),time.labels=levels(a$V3),xlab="",x11=FALSE)
  dev.off()
  png(filename = paste0(path,'dmin.png'),width = 20,height = 20, units = "cm", res = 300)
  Dmin(mfuzz.s,1.25,crange=seq(4,40,4),repeats=3,visu=TRUE)
  dev.off()
  pdf(file = paste0(path,'dmin.pdf'),width = 10,height = 10)
  Dmin(mfuzz.s,1.25,crange=seq(4,40,4),repeats=3,visu=TRUE)
  dev.off()
}

MW <- peptide.temp$"MH+ [Da]"
Score <- peptide.temp$IonScore
MassError <- peptide.temp$"ΔM [ppm]"

extract.pro.sites <- function(x){
  pga.m <- x[,c("Protein Group Accessions","Modifications in Proteins")]
  temp <- data.frame(Accession = "Accession", mid = "mid",stringsAsFactors = FALSE)
  for (i in 1:nrow(pga.m)) {
    ps <- strsplit(pga.m[i,1],"; ")[[1]]
    for (p in ps) {
      if(is.na(pga.m[i,2])){
        a <- data.frame(Accession = p, mid = NA,stringsAsFactors = FALSE)
      }else{
        Fnum <- regexpr(paste0(p, " (.+?)\\]"), pga.m[i,2], perl = TRUE)
        if(attr(Fnum, "match.length") != -1){
          L <- c()
          informationsites <- gsub("(.+\\[)|(\\];?)","",substr(pga.m[i,2],Fnum, Fnum+attr(Fnum,"match.length")))
          sites <- strsplit(informationsites,"; ")[[1]]
          for (site in sites) {
            sitenum <- regexpr("([STYK]\\d+\\(.+\\))|(N-Term)", site, perl = TRUE)
            if(attr(sitenum, "match.length") != -1)
              L <- c(L, site)
          }
          a <- data.frame(Accession = p, mid = ifelse(is.null(L),NA,paste0(L, collapse = ";")),
                          stringsAsFactors = FALSE)
        }else{
          a <- data.frame(Accession = p, mid = NA,stringsAsFactors = FALSE)
        }
      }
      temp <- rbind(temp, a)
    }
  }
  return(temp[-1,])
}
pro.sites.temp <- extract.pro.sites(peptide.temp)

pro.sites.merge <- plyr::ddply(pro.sites.temp, "Accession", function(x){
  tmp <- na.omit(x)
  if(nrow(tmp) == 0){
    return("&0&0&0&0")
  }else{
    sites <- strsplit(paste0(tmp[,2],collapse = ";"),";")[[1]] %>% unique()
    s.num <- 0
    t.num <- 0
    y.num <- 0
    for (site in sites) {
      if(substr(site,1,1) == "S")
        s.num <- s.num + 1
      if(substr(site,1,1) == "T")
        t.num <- t.num + 1
      if(substr(site,1,1) == "Y")
        y.num <- y.num + 1
    }
    return(paste0(paste0(sites,collapse = "; "),'&',as.character(length(sites)), '&', as.character(s.num), '&', 
                  as.character(t.num), '&', as.character(y.num)))
  }
})
if(type == "Phospho"){
  pro.sites.result <- data.frame(Accession = pro.sites.merge$Accession, 
                                 sites = apply(pro.sites.merge, 1, function(x){strsplit(x[2],"&")[[1]][1]}),
                                 AAs = new_protein[pro.sites.merge$Accession,"AAs"],
                                 total = apply(pro.sites.merge, 1, function(x){as.numeric(strsplit(x[2],"&")[[1]][2])}),
                                 Snum = apply(pro.sites.merge, 1, function(x){as.numeric(strsplit(x[2],"&")[[1]][3])}),
                                 Tnum = apply(pro.sites.merge, 1, function(x){as.numeric(strsplit(x[2],"&")[[1]][4])}),
                                 Ynum = apply(pro.sites.merge, 1, function(x){as.numeric(strsplit(x[2],"&")[[1]][5])}),
                                 stringsAsFactors = FALSE)
}else{
  pro.sites.result <- data.frame(Accession = pro.sites.merge$Accession, 
                                 sites = apply(pro.sites.merge, 1, function(x){strsplit(x[2],"&")[[1]][1]}),
                                 AAs = new_protein[pro.sites.merge$Accession,"AAs"],
                                 total = apply(pro.sites.merge, 1, function(x){as.numeric(strsplit(x[2],"&")[[1]][2])}),
                                 stringsAsFactors = FALSE)
}

pro.sites.result <- pro.sites.result[which(pro.sites.result$sites != ""),]
write.table(pro.sites.result,paste(path,ifelse(type == "Phospho", "PhosphorylatedSite_Statistic.csv", "ModificationSite_Statistic.csv"),sep=""),row.names=FALSE,col.names=TRUE,sep=",")

# 判断是什么修饰
modify.type <- ifelse(type == "Phospho", "Phospho", "Modification")

# 统计修饰位点修饰肽段及修饰蛋白
Modified_quant <- subset(peptide.temp,peptide.temp$"Identified or Quantified peptide"=="Quantified")
pro.sites.quant.temp <- extract.pro.sites(Modified_quant)

pro.sites.quant.merge <- plyr::ddply(pro.sites.quant.temp, "Accession", function(x){
  tmp <- na.omit(x)
  if(nrow(tmp) == 0){
    return(0)
  }else{
    sites <- strsplit(paste0(tmp[,2],collapse = ";"),";")[[1]] %>% unique()
    return(length(sites))
  }
})

Modified_num <- c(sum(pro.sites.result$total),length(unique(peptide.temp$Sequence)),length(unique(pro.sites.temp$Accession)))
Modified_quant_num <- c(sum(pro.sites.quant.merge$V1),length(unique(Modified_quant$Sequence)),length(unique(pro.sites.quant.temp$Accession)))


no_num <- Modified_num - Modified_quant_num
tonum <- c(no_num[1],Modified_quant_num[1],no_num[2],Modified_quant_num[2],no_num[3],Modified_quant_num[3])
Modified_result <- data.frame(type=c(rep(paste0(type,"sites"),2),rep(paste0(type,"peptides"),2),rep(paste0(type,"proteins"),2)),
                              num=tonum,col=c("a","b","c","d","e","f"),stringsAsFactors = F)
Modified_result$type <- factor(Modified_result$type,levels = Modified_result$type[c(5,3,1)])
write.table(data.frame(positionnum=c(Modified_num[1],Modified_quant_num[1]),peptidenum=c(Modified_num[2],Modified_quant_num[2]),
                       proteinnum=c(Modified_num[3],Modified_quant_num[3]),stringsAsFactors = F),file = paste0(path, modify.type, "Statistic.csv"),sep = ',',
            col.names = TRUE,row.names = FALSE,quote = FALSE)
# 绘图
max.num <- ifelse((tonum[1]+tonum[2])>=(tonum[3]+tonum[4]),tonum[1]+tonum[2],tonum[3]+tonum[4])
if(type == "Acetyl"){
  start.positon <- 0.265
}else if(type == "Phospho"){
  start.positon <- 0.3
}
quan_positon <- (start.positon*12+(11-start.positon*12)*(tonum[2]/2/max.num))/12
iden_positon <- (start.positon*12+(11-start.positon*12)*((tonum[2] + tonum[1]/2)/max.num))/12
pro1_position <- (start.positon*12+(11-start.positon*12)*(tonum[6]/2/max.num))/12
pro2_position <- (start.positon*12+(11-start.positon*12)*((tonum[6] + tonum[5]/2)/max.num))/12
p <- ggplot(Modified_result, aes(x= type, y = num, fill = col)) +
  geom_bar(stat="identity",width = 0.4) + 
  scale_fill_manual(values = c("#63B8FF","#473C8B","#FFC1C1","#EE4000","#FFEBCD","#FFA500"))+   #c("#CD3333","#F08080","#458B00","#54FF9F")
  coord_flip() +
  theme(axis.title = element_blank(),
        axis.line.y= element_line(size = 1),
        axis.line.x.bottom = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.x.bottom = element_blank(),
        axis.text.x.bottom = element_blank(),
        panel.background = element_blank(),
        plot.margin = margin(2, 1, 2, 1, "cm"),
        legend.position = "none") + 
  scale_y_continuous(expand = c(0,0))+
  scale_x_discrete(expand = c(0,0))
gp <- ggdraw(p) + draw_label("Quantified",x=quan_positon,y=0.85,size = 12) + 
  draw_label("Identified",x=iden_positon,y=0.85,size = 12)+
  draw_label(tonum[2],x=quan_positon,y=0.64,size = 10)+
  draw_label(tonum[1]+tonum[2],x=iden_positon,y=0.64,size = 10)+
  draw_label(tonum[4],x=(start.positon*12+(11-start.positon*12)*(tonum[4]/2/max.num))/12,y=0.44,size = 10)+
  draw_label(tonum[3]+tonum[4],x=(start.positon*12+(11-start.positon*12)*((tonum[4] + tonum[3]/2)/max.num))/12,y=0.44,size = 10)+
  draw_label(tonum[6],x=pro1_position,y=0.24,size = 10)+
  draw_label(tonum[5]+tonum[6],x=pro2_position+ifelse(pro2_position-pro1_position>=0.025,0,0.05),y=0.24,size = 10)

png(filename = paste(path, modify.type, "Statistic.png",sep=""),width = 12,height = 8,units ="cm",bg="white",res=300)
gp
dev.off()

other.type <- ifelse(type == 'Phospho', 'Phosphorylated', 'Modification')

#  绘制每个蛋白内修饰位点分布图
Frequency <- table(cut(pro.sites.result[,4],c(0:15,Inf)))
Lab <- round(sum(Frequency[-1])/sum(Frequency)*100,2) # >=2的位点蛋白的比例
plotdata <- data.frame(sitenum=c(1:16),Frequency,tname=rep(paste0(other.type, " Site Distribution"),16),stringsAsFactors = FALSE) # 形成绘图的data.frame 
plotdata$sitenum <- factor(plotdata$sitenum)
p <- ggplot(plotdata,aes(x=sitenum,y=Freq)) + geom_bar(stat="identity",width = 0.8,fill = "#473C8B")+
  scale_y_continuous(expand = c(0,0),limits=c(0,max(Frequency)*1.2))+
  scale_x_discrete(label=c(1:15,">=16"))+
  labs(y = paste0("The number of ", other.type, " Proteins"), x = paste0("The Number of ", other.type, "Sites in a protein")) +
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.title.x=element_text(size = 14,margin = margin(c(15,0,0,0))),
        axis.title.y=element_text(size = 14, margin = margin(c(0,20,0,0))),
        strip.text = element_text(size = 14),
        plot.margin = unit(c(2.5,6,1.5,6),"lines"),
        legend.position = "none")+
  facet_grid(cols = vars(tname), scales = "free", space = "free")+
  annotate("text",x=12,y=max(Frequency),label=paste(Lab,"%>=2 sites",sep=""))+
  annotate("text",x=12,y=max(Frequency)*0.92,label=paste(as.vector(pro.sites.result[which(pro.sites.result[,4]>=max(pro.sites.result[,4]))[1],1]),
                                                         "=",max(pro.sites.result[,4])," sites",sep=""))
# 绘制分布图
png(filename = paste(path, other.type, "SitesInPro.png",sep=""),width = 23,height = 12,units ="cm",bg="white",res=300)
p
dev.off()

# 绘制修饰位点频率分布图
tmp <- pro.sites.result[,c(4,3)]
Freq <- tmp[,1]/tmp[,2]*100
maxaxis <- max(abs(ceiling(min(log2(Freq)))),ceiling(max(log2(Freq))))
png(filename = paste(path, other.type, "Frequency.png",sep=""),width = 16,height = 12,units ="cm",bg="white",res=300)
par(mar=c(6,8,5,8)+0.1,font.lab=1,cex.axis=0.8,cex.lab=1,font=1,cex=1)  
boxplot(log2(Freq),col = "#473C8B",width = 0.6,ylab=paste0("log2 ", other.type, " Frequency"),boxwex = 0.25,ylim=c(-maxaxis*1.5,maxaxis*1.4+2),yaxt="n")
text(1,max(log2(Freq)*1.25,na.rm=TRUE),paste("Mean Frequency=",round(mean(Freq),2),"%",sep=""))
rect(xleft = 0.462,ybottom = maxaxis*1.4,xright=1.54,ytop = maxaxis*1.4+2.6,col = "grey",lwd = 2,border = "black")
text(1,maxaxis*1.4+1.3,paste0(other.type, " Site Frequency"))
axis(2,at=c(-maxaxis,0,maxaxis),label=c(-maxaxis,0,maxaxis))
dev.off()

# 磷酸化统计STY分布比例
if(type == "Phospho"){
  S <- round(sum(pro.sites.result$Snum)/sum(pro.sites.result$total)*100,2)
  T <- round(sum(pro.sites.result$Tnum)/sum(pro.sites.result$total)*100,2)
  Y <- round(sum(pro.sites.result$Ynum)/sum(pro.sites.result$total)*100,2)
  Label <- paste(c("S","T","Y"),":",c(S,T,Y),"%",sep="")
  png(filename = paste(path,"Phospho_STY_Distribution.png",sep=""),width = 20,height = 18,units ="cm",bg="white",res=300)
  par(mar=c(4, 4, 3, 4)+0.1,font.lab=2,font.axis=1,cex.lab=0.8,cex.axis=0.8)
  pie(c(S,T,Y),labels=Label,col=c("#473C8B","#EE4000","#FFA500"),cex=1.5)
  dev.off()
}
ModifiedSiteAnnot <-rbind(paste(as.character(Lab),"%>=2 sites",sep=""),
                          paste0(pro.sites.result[which(pro.sites.result$total>=max(pro.sites.result$total))[1],1],"=",
                                 as.character(max(pro.sites.result[,4]))," sites"),
                          paste("Mean Frequency=",round(mean(Freq,na.rm=TRUE),2),"%",sep=""))
ModifiedSiteAnnot <-rbind(ModifiedSiteAnnot,paste("Site:",as.character(tonum[1]+tonum[2]),sep=""),paste("Peptide:",as.character(tonum[3]+tonum[4]),sep=""),paste("Protein:",as.character(tonum[5]+tonum[6]),sep=""))
write.table(ModifiedSiteAnnot,paste(path,"ModifiedSiteAnnot.txt",sep=""),row.names=FALSE,col.names=FALSE,sep="\t")

# Molecular Weight Distribution
# *****************************************************************************************************************
break.points <- c(seq(0,10000,by=1000),Inf)
label <- levels(cut(MW,break.points,dig.lab=5))  
#  绘制频率表
Frequency <- table(cut(MW,break.points))        # 频数表
Freq <- prop.table(Frequency)*100               # 频率表,prop.table()函数可将频数转化为频率
x <- data.frame(label,as.vector(Frequency),as.vector(Freq),cumsum(as.vector(Freq)),type=rep("Molecular Weight Distribution",length(Frequency)),stringsAsFactors = F)
colnames(x) <- c("Label","Frequency","Freq","Cumulative_Freq","type")
x$Label <- factor(x$Label,levels = x$Label)
#  绘图
p1 <- ggplot(x,aes(x=Label,y=Frequency))+geom_bar(stat = "identity",fill="grey")+ theme_bw() +
  labs(x="Molecular(Da)",y=paste0("The Number of ", other.type, " Peptides"))+
  theme(
    plot.margin = unit(c(1,2,1,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.text.x = element_text(angle = 90,vjust = 0.25),
    axis.title.x = element_text(size = 13,vjust = -5),
    axis.title.y = element_text(size = 13,vjust = 8),
    axis.text.y = element_text(size = 11, family = ""),
    axis.line.y = element_line(size = 0.5)
  )+scale_y_continuous(expand = c(0,0),limits = c(0,max(x$Frequency)*1.1))+
  facet_grid(cols = vars(type), scales = "free", space = "free")
p2 <- ggplot(x,aes(x=Label,y=Cumulative_Freq, group = 1)) + geom_line(color="red") + geom_point(color="red") + theme_bw() +
  labs(x="Molecular(Da)",y=paste0("The Percentage of ", other.type, " Peptides"))+
  theme(
    plot.margin = unit(c(1,2,1,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.title.y = element_text(size = 13,vjust = 5),
    axis.text.y = element_text(size = 11, family = ""),
    axis.line.y = element_line(size = 0.5)
  )+
  scale_y_continuous(expand = c(0,0),limits = c(0,max(x$Cumulative_Freq)*1.1),breaks = c(0,25,50,75,100),labels = c("0%","25%","50%","75%","100%"))
png(filename = paste(path,"Molecular_Weight_Distribution.png",sep=""),width = 23,height = 16,units ="cm",bg="white",res=300)
ggplot2.two_y_axis(p1,p2)
dev.off()

# Score Distribution
# *****************************************************************************************************************
break.points <- c(seq(0,max(Score,na.rm=TRUE),by=20),Inf)
label <- levels(cut(Score,break.points))  
#  绘制频率表
Frequency <- table(cut(Score,break.points))     # 频数表
Freq <- prop.table(Frequency)*100               #  频率表,prop.table()函数可将频数转化为频率
x <- data.frame(label,as.vector(Frequency),as.vector(Freq) ,cumsum(as.vector(Freq)),type=rep("Score Distribution",length(Frequency)),stringsAsFactors = F)
colnames(x) <- c("Label","Frequency","Freq","Cumulative_Freq","type") # 标签，频数，频率，累积频率
x$Label <- factor(x$Label,levels = x$Label)
QC <-100-round(x[grep(",20]",x[,1],fixed=TRUE),4],2)
Median <- round(median(Score,na.rm=TRUE),2)
p1 <- ggplot(x,aes(x=Label,y=Frequency))+geom_bar(stat = "identity",fill="grey")+ theme_bw() +
  labs(x="Score",y=paste0("The Number of ", other.type, " Peptides"))+
  theme(
    plot.margin = unit(c(1,2,1,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.text.x = element_text(angle = 90,vjust = 0.25),
    axis.title.x = element_text(size = 13,vjust = -5),
    axis.title.y = element_text(size = 13,vjust = 8),
    axis.text.y = element_text(size = 11, family = ""),
    axis.line.y = element_line(size = 0.5)
  )+scale_y_continuous(expand = c(0,0),limits = c(0,max(x$Frequency)*1.2))+
  facet_grid(cols = vars(type), scales = "free", space = "free")+
  annotate("text",x=x$Label[nrow(x)-1],y=max(x$Frequency)*1.06,label=paste("Percentage =",QC,"%(Score>20)",sep=""))+
  annotate("text",x=x$Label[nrow(x)-1],y=max(x$Frequency)*1.13,label=paste("Median Score = ",Median,sep=""))
p2 <- ggplot(x,aes(x=Label,y=Cumulative_Freq, group = 1)) + geom_line(color="red") + geom_point(color="red") + theme_bw() +
  labs(x="Score",y=paste0("The Percentage of ", other.type, " Peptides"))+
  theme(
    plot.margin = unit(c(1,2,1,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.title.y = element_text(size = 13,vjust = 5),
    axis.text.y = element_text(size = 11, family = ""),
    axis.line.y = element_line(size = 0.5)
  )+
  scale_y_continuous(expand = c(0,0),limits = c(0,max(x$Cumulative_Freq)*1.2),breaks = c(0,25,50,75,100),labels = c("0%","25%","50%","75%","100%"))
png(filename = paste(path,"Score_Distribution.png",sep=""),width = 23,height = 16,units ="cm",bg="white",res=300)
ggplot2.two_y_axis(p1,p2)
dev.off()
annot <-paste("Median Score = ",Median,"\n","Percentage =",QC,"% (Score>20)",sep="")
write.table(annot,paste0(path,"PeptideScore.txt"),row.names=FALSE,col.names=FALSE,sep=",")

# Peptide Length Distribution
# ********************************************************************************************************************
SeqLen <- nchar(as.character(unique(peptide.temp$Sequence))) - 8   # 获取每条肽段序列长度存入变量SeqLen 
break.points <-c(seq(1,max(SeqLen),by=2),Inf)        
label <- levels(cut(SeqLen,break.points))
Frequency <- table(cut(SeqLen,break.points))
Freq <- as.vector(Frequency) /sum(as.vector(Frequency) )*100
pep_length <- data.frame(lab=label,freq=Freq,type=rep(paste0("The Length Distribution of ", other.type, " Peptides"),length(label)),stringsAsFactors = F)
pep_length$lab <- factor(pep_length$lab,levels = pep_length$lab[1:nrow(pep_length)])
png(filename = paste(path, other.type, "_Peptide_Length_Distribution.png",sep=""),width = 23,height = 12,units ="cm",bg="white",res=300)
ggplot(data=pep_length,aes(x=lab,y=freq))+geom_bar(stat = "identity",fill="grey")+
  labs(x=paste0("The Length of the ", other.type, " peptides in Amino Acids"), y=paste0("The Percentage of ", other.type, " Peptides"))+
  theme_bw()+
  theme(
    plot.margin = unit(c(1,2,1,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.title.x = element_text(size = 13,vjust = -5),
    axis.title.y = element_text(size = 13,vjust = 8),
    strip.text = element_text(size = 13),
    axis.text.x = element_text(angle = 90,vjust = 0.25)
  ) +
  scale_y_continuous(expand = c(0, 0),limits = c(0,max(pep_length$freq)*1.1),breaks = seq(0,ceiling(max(pep_length$freq)),by=ceiling(ceiling(max(pep_length$freq))/5)),labels = paste0(as.character(seq(0,ceiling(max(pep_length$freq)),by=ceiling(ceiling(max(pep_length$freq))/5))),"%"))+
  facet_grid(cols = vars(type), scales = "free", space = "free")
dev.off()

# Mass Error Distribution
# ********************************************************************************************************************
mass_error <- data.frame(MassError=MassError,Score=Score,type=rep("Mass Error Distribution",length(MassError)),stringsAsFactors = F)
png(filename =paste(path,"Mass_Error_Distribution.png",sep=""),width = 23,height = 12,units ="cm",bg="white",res=300)
ggplot(data = mass_error,aes(x=MassError,y=Score)) + geom_point(col="grey") +
  labs(x="Mass Error(ppm)", y=paste0(other.type, " Peptide Scores"))+
  theme_bw()+
  theme(
    plot.margin = unit(c(2,2,2,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.title.x = element_text(size = 13,vjust = -5),
    axis.title.y = element_text(size = 13,vjust = 8),
    strip.text = element_text(size = 13)
  ) +
  facet_grid(cols = vars(type), scales = "free", space = "free")
dev.off()

# 生成附件2_修饰肽段显著性差异分析列表
# ******************************************************************************************
# 丰度比(Ratio)函数
protein_ratio_pic <- function(logFC,filepath){
  pratio <- data.frame(lab=factor(levels(cut(logFC,seq(-3,3+0.1,by=0.1))),levels = levels(cut(logFC,seq(-3,3+0.1,by=0.1)))), #横坐标
                      freq=as.vector(table(cut(logFC,seq(-3,3+0.1,by=0.1)))), # 频数
                       type=rep(paste0(other.type, " Peptide Ratio Distribution"),length(seq(-3,3+0.1,by=0.1))-1),stringsAsFactors = F)
  stick <- c("-3"," "," "," "," ","-2.5"," "," "," "," ","-2"," "," "," "," ","-1.5"," "," "," "," ","-1"," "," "," "," ","-0.5"," "," "," "," ","0",
             " "," "," "," ","0.5"," "," "," "," ","1"," "," "," "," ","1.5"," "," "," "," ","2"," "," "," "," ","2.5"," "," "," "," ","3")
  png(filename = filepath,width = 23,height = 12,units ="cm",bg="white",res=300)
  p <- ggplot(pratio,aes(x=lab,y=freq)) + geom_bar(stat = "identity",fill="grey",width = 0.8)+
    theme_bw()+
    labs(x=paste("log2(",group1,"/",group2,")",sep=""),y=paste0("The Number of ", other.type, " Peptides"))+
    theme(
      plot.margin = unit(c(1,2,1,2),"cm"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      axis.title.x = element_text(size = 13,vjust = -5),
      axis.title.y = element_text(size = 13,vjust = 8),
      strip.text = element_text(size = 13),
      axis.text.x = element_text(vjust = 0.25),
      axis.ticks.x = element_blank()
    ) +
    scale_y_continuous(expand = c(0, 0),limits = c(0,max(pratio$freq)*1.1))+
    scale_x_discrete(labels=stick)+
    facet_grid(cols = vars(type), scales = "free", space = "free")
  print(p)
  dev.off()
}

calc.sigAB <- function(total, foldchange, type, path){
  if(type == "A"){
    write.table(foldchange,file = paste0(path,"/sigA.txt"),col.names = TRUE,row.names = F,sep = "\t",quote = F)
  }else{
    sigB <- data.frame(t = total, foldchange, stringsAsFactors = FALSE)
    write.table(sigB,file = paste0(path,"/sigB.txt"),col.names = T,row.names = F,sep = "\t",quote = F)
  }
  print(paste0(script.path, "significanceAB/cala_SigAB.exe ", path, " ", type))
  system(paste0("'" ,script.path, "significanceAB/cala_SigAB.exe' ", path, " ", type))
  sig <- read.table(paste0(path, "/result_sig", type, ".txt"), header = FALSE, sep = '\t',quote = "",stringsAsFactors = FALSE)[,1]
  return(sig)
}

extract_dif <- function(dif, difpath, groupvs, fixlength, wb){
  dif1 <- subset(dif,(dif[,ncol(dif)-1]>fc|dif[,ncol(dif)-1]<(1/fc))&dif[,ncol(dif)]<0.05)
  dif1 <- dif1[order(-dif1[,ncol(dif1)-1]),]
  len1 <- nrow(subset(dif1,dif1[,ncol(dif1)-1]>fc))
  len2 <- nrow(dif1)-len1
  dif <- rbind(dif1,subset(dif,dif[,ncol(dif)-1]<=fc&dif[,ncol(dif)-1]>=(1/fc)&dif[,ncol(dif)]<0.05),subset(dif,dif[,ncol(dif)]>=0.05))
  diflist <- unlist(apply(dif1, 1, function(x){return(strsplit(x[3],"; ")[[1]][1])})) %>% unique()
  write.table(diflist, paste(difPath,"diff_list.txt",sep=""), row.names=F, col.names=F, quote=F) # 输出diff_list
  
  #形成diff_display
  zj <- data.frame(group=rep(groupvs,4),seqs=c(length(which(dif1[,ncol(dif1)-1]>10)),length(which(dif1[,ncol(dif1)-1]<10&dif1[,ncol(dif1)-1]>fc))
                                                    ,length(which(dif1[,ncol(dif1)-1]>0.1&dif1[,ncol(dif1)-1]<1/fc)),length(which(dif1[,ncol(dif1)-1]<0.1))),
                   col=c("xu","u","d","xd"))
  
  #cluster输出
  cluster_path <- createdir(paste0(difPath,"/CLUSTER/"))
  if(nrow(dif1)<5){
    write.table("差异蛋白数目少，无法进行聚类分析",paste(cluster_path,"/备注.txt",sep=""),row.names=F,col.names=F,quote=F)
  }else{
    IDs<-c(1:nrow(dif1))
    for (j in 1:nrow(dif1)) {
      IDs[j]<-paste(j, strsplit(dif1$`Protein Group Accessions`[j],"; ")[[1]][1],substr(dif1[j,1],5,nchar(dif1[j,1])-4),dif1$Modifications[j],sep = "|")
    }
    cluster <- data.frame(IDs, dif1[,c(samples[which(samples[,3] == group1), 2],samples[which(samples[,3] == group2), 2])],stringsAsFactors = FALSE,check.names = FALSE)
    write.table(cluster,file=paste(cluster_path,"/1.txt",sep=""),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    if(IS){
      cluster <- log2(matrix(as.numeric(as.matrix(cluster[,-1])),nrow=nrow(cluster),dimnames=list(dif1[,1],colnames(cluster)[-1])))
      cluster <- data.frame(ID=IDs,cluster,stringsAsFactors = F,check.names = F)
    }else{
      if(ncol(cluster) == 3){
        med <- apply(cluster[,-1], 2, median, na.rm=TRUE)
        cluster_result <- data.frame(cluster[,1], log2(cluster[,2]/med[1]), log2(cluster[,3]/med[2]), stringsAsFactors = FALSE)
        colnames(cluster_result) <- colnames(cluster)
        cluster <- cluster_result
      }else{
        cluster <- matrix(as.numeric(as.matrix(cluster[,-1])),nrow=nrow(cluster),dimnames=list(dif1[,1],colnames(cluster)[-1]))
        cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
        cluster <- data.frame(ID=IDs,cluster,stringsAsFactors = F,check.names = F)
      }
    }
    write.table(cluster,file=paste0(cluster_path,"cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
  }
    
  #annot输出
  annot <- data.frame(Protein="p", Sequence="s", Modifications="m", a=0, b=0, stringsAsFactors = FALSE)
  for (j in 1:nrow(dif1)) {
    dif.pros <- strsplit(dif1$`Protein Group Accessions`[j], "; ")[[1]][1]
    annot.per <- data.frame(Protein=dif.pros, Sequence=rep(dif1$Sequence[j], length(dif.pros)), Modifications=rep(dif1$Modifications[j], length(dif.pros)), 
                            a=rep(dif1[j,(ncol(dif1)-1)], length(dif.pros)), b=rep(dif1[j,ncol(dif1)], length(dif.pros)), stringsAsFactors = FALSE)
    annot <- rbind(annot,annot.per)
  }
  colnames(annot)[(ncol(annot)-1):ncol(annot)] <- colnames(dif1)[(ncol(dif1)-1):ncol(dif1)]
  write.table(annot[-1,],paste0(difPath,"1.txt"),sep='\t',row.names=FALSE,col.names=TRUE,quote=FALSE)

  write.table(subset(dif1,dif1[,ncol(dif1)-1]>fc)[,c("Protein Group Accessions", "Modifications in Proteins")], 
              paste0(difPath,"cal_up_motif.txt"), sep='\t',row.names=FALSE,col.names=TRUE,quote=FALSE)   #为提取motif>序列上调的文件
  write.table(subset(dif1,dif1[,ncol(dif1)-1]<fc)[,c("Protein Group Accessions", "Modifications in Proteins")], 
              paste0(difPath,"cal_down_motif.txt"), sep='\t',row.names=FALSE,col.names=TRUE,quote=FALSE)   #为提取motif序列下调的文件

  #输出excel 
  #标色参数
  sty1<-createStyle(fgFill="red")
  sty2<-createStyle(fgFill="#92D050")
  sheet_width <- 12.88
  #形成差异sheet
  sheetname1<-paste0(groupvs,"显著性差异分析")
  if(nchar(sheetname1)>31)
    sheetname1<-substr(sheetname1, 1, 31)
  creatsheets(wb,sheetname1,sheet_width,nrow(dif),ncol(dif))
  addStyle(wb,sheetname1,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname1,createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength+1):(fixlength+ncol(quant1)), gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname1,createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength+ncol(quant1)+2):(ncol(dif)-3), gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname1,createStyle(fgFill = "#104E8B"), rows = 1, cols = grep("average", colnames(dif)), gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname1,createStyle(fgFill = "#528B8B"), rows = 1, cols = (ncol(dif)-1):ncol(dif), gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheetname1, createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(dif), gridExpand = TRUE,stack=TRUE)
  #标色
  if(len1==0&len2!=0){
    addStyle(wb, sheet=sheetname1, sty2, rows = 2:(len2+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  if(len1!=0&len2==0){
    addStyle(wb, sheet=sheetname1, sty1, rows = 2:(len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  if(len1!=0&len2!=0){
    addStyle(wb, sheet=sheetname1, sty1, rows = 2:(len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
    addStyle(wb, sheet=sheetname1, sty2, rows = (len1+2):(len2+len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  #写入数据
  writeData(wb,sheet=sheetname1,dif,colNames=TRUE,rowNames=FALSE)
   
  #记录差异蛋白的一些情况，占总蛋白的百分数
  record<-c(groupVs[i,1],paste0(len1,"(",round(len1/nrow(peptide.temp),3)*100,")"),paste0(len2,"(",round(len2/nrow(peptide.temp),3)*100,")"),
                           paste0(len1+len2,"(",round((len1+len2)/nrow(peptide.temp),3)*100,")"))
  return(list(one = zj, two = record))
}

#输出计算sigA或sigB的差异比较组的函数
export_dif_sigAB <- function(quant1,quant2,new_protein,fixlength,group1,group2,path,wb,protein_ratio_pic){
  remove_flag <- union(which(apply(quant1, 1, function(x){return(sum(is.na(x))>=(length(x)/2))})==TRUE),
                       which(apply(quant2, 1, function(x){return(sum(is.na(x))>=(length(x)/2))})==TRUE))
  #定量表的输出
  export_quantify <- new_protein[-remove_flag,1:fixlength]
  if(ncol(quant1)!=1){
    export_quantify <- data.frame(export_quantify,quant1[-remove_flag,],apply(quant1[-remove_flag,],1,mean,na.rm=TRUE),stringsAsFactors = F,check.names = F)
    colnames(export_quantify)[(fixlength+1):ncol(export_quantify)] <- c(colnames(quant1),paste0("average ",group1))
  }else{
    export_quantify <- data.frame(export_quantify,quant1[-remove_flag,],stringsAsFactors = F,check.names = F)
    colnames(export_quantify)[ncol(export_quantify)] <- colnames(quant1)
  }
  averagenum1 <- ncol(export_quantify)
  if(ncol(quant2)!=1){
    export_quantify <- data.frame(export_quantify,quant2[-remove_flag,],apply(quant2[-remove_flag,],1,mean,na.rm=TRUE),stringsAsFactors = F,check.names = F)
    colnames(export_quantify)[(ncol(export_quantify)-ncol(quant2)):ncol(export_quantify)] <- c(colnames(quant2),paste0("average ",group2))
  }else{
    export_quantify <- data.frame(export_quantify,quant2[-remove_flag,],stringsAsFactors = F,check.names = F)
    colnames(export_quantify)[ncol(export_quantify)] <- colnames(quant2)
  }
  averagenum2 <- ncol(export_quantify)
  export_quantify$foldchange <- export_quantify[,averagenum1]/export_quantify[,averagenum2]
  colnames(export_quantify)[ncol(export_quantify)] <- paste0(group1,'/',group2)
  # 绘制丰度比(Ratio)分布图
  logFC <- log2(export_quantify[,ncol(export_quantify)])
  protein_ratio_pic(logFC = logFC,filepath = paste0(getwd(),"/Evaluation/Ratio_Distribution_",group1,"_vs_",group2,".png"))

  # 计算sigA或者B
  total <- data.frame(quant1[-remove_flag,],quant2[-remove_flag,],stringsAsFactors = F,check.names = F)
  sig <- calc.sigAB(apply(total, 1, sum), as.data.frame(export_quantify[,ncol(export_quantify)]), opt$sig, path)
  export_quantify$sig <- sig
  colnames(export_quantify)[ncol(export_quantify)] <- paste0("Significance ", opt$sig)
  dif <- export_quantify
  rm(export_quantify)
  result <- extract_dif(dif, difpath, paste0(group1,"_vs_",group2), fixlength, wb)
  return(result)
}

#读取需要生信分析的差异组数
groupVs <- read.table('groupvs.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",stringsAsFactors = FALSE,check.names = TRUE)  # 读取需要生信分析的差异组数
record <- c("group","Increased(%)","Decreased(%)","all(%)")  #存储各个比较组的差异蛋白数目和各个比较组的相关系数
#形成diff_display.png的准备数据
diff_display <- data.frame(group="group",seqs=1,col="a")
wb <- createWorkbook()
for (i in 1:nrow(groupVs)) {
  difPath <- createdir(paste0(getwd(), "/", groupVs[i,1], "/"))
  group1 <- unlist(strsplit(groupVs[i,1],"_vs_"))[1]
  group2 <- unlist(strsplit(groupVs[i,1],"_vs_"))[2]
  quant1 <- Quant[,samples[which(samples[,3] == group1), 2]]
  if(!is.data.frame(quant1)){
    quant1 <- as.data.frame(quant1)
    colnames(quant1) <- samples[which(samples[,3] == group1), 2]
  }
  quant2 <- Quant[,samples[which(samples[,3] == group2), 2]]
  if(!is.data.frame(quant2)){
    quant2 <- as.data.frame(quant2)
    colnames(quant2) <- samples[which(samples[,3] == group2), 2]
  }
  # 如果每个样品组的重复数大于3的话用t-test统计检验方法
  if((ncol(quant1)>=3&ncol(quant2)>=3)){
    quantify_flag <- intersect(which(apply(quant1, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE),
                               which(apply(quant2, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE))
    dif <- data.frame(peptide.temp[quantify_flag,1:fixlength],quant1[quantify_flag,],apply(quant1[quantify_flag,],1,mean,na.rm=TRUE),
                      quant2[quantify_flag,],apply(quant2[quantify_flag,],1,mean,na.rm=TRUE),stringsAsFactors = F,check.names = F)
    colnames(dif)[c(fixlength+ncol(quant1)+1,ncol(dif))] <- c(paste0("average ",group1),paste0("average ",group2))
    dif$foldchange <- apply(quant1[quantify_flag,],1,mean,na.rm=TRUE)/apply(quant2[quantify_flag,],1,mean,na.rm=TRUE)
        if( length(which(dif$foldchange == Inf)) > 0){
    dif <- dif[-which(dif$foldchange == Inf), ]
        }
    colnames(dif)[ncol(dif)] <- paste0(group1,"/",group2)
    logFC <- log2(dif[,ncol(dif)])
    if(is.null(opt$sig)){
      pvalue<-c()          # 用于存储p值
      for(j in 1:nrow(dif)){
        pvalue[j]<-t.test(quant1[quantify_flag,][j,],quant2[quantify_flag,][j,],paired=FALSE,var.equal = TRUE)$p.value
      }
      dif$"t test p value" <- pvalue
      # Volcano plot (判断2组样品绘制VolcanoPlot)
      # ********************************************************************************************
      PValue <- -log10(dif$"t test p value")      # P值列名设置为Pvalue 
      cols <- factor(ifelse(PValue > -log10(0.05)&abs(logFC) > log2(fc),ifelse( logFC> log2(fc),'up','down'),'unchange'),levels = c("unchange","down","up"))
      mycols <- c("up" = "red", "down" = "blue", "unchange" = "grey")
      levels(cols) <- c("unchange","down","up")
      xmax<-max(abs(logFC),na.rm = TRUE)
      volresult <- data.frame(logFC=logFC, pvalue=PValue, mcols=cols,name=rep("Volcano Plot",length(logFC)),stringsAsFactors = F)
      p <- ggplot(data = volresult, aes(x = logFC, y = pvalue, color = cols))+geom_point(alpha=0.8, size = 1.5)+scale_color_manual(values = mycols)+
        xlim(-xmax-1, xmax+1)+theme_bw(base_size = 18) + 
        labs(y = "-log10(p-value)", x = paste("log2(",group1,"/",group2,")",sep="")) +
        theme(axis.title = element_text(size = 12))+
        guides(colour = guide_legend(title = "Regulated Type", title.theme = element_text(size = 10), label.theme = element_text(size = 8)))+
        facet_grid(cols = vars(name), scales = "free", space = "free")
      png(filename = paste(path_vol,"Volcano_Plot_",group1,"_vs_",group2,".png",sep=""),width = 18,height = 12,units ="cm",bg="white",res=300)
      print(p)
      dev.off()
    }else{
      total <- data.frame(quant1[quantify_flag,],quant2[quantify_flag,],stringsAsFactors = F,check.names = F)
      sig <- calc.sigAB(apply(total, 1, sum), as.data.frame(dif[,ncol(dif)]), opt$sig, difPath)
      dif$sig <- sig
      colnames(dif)[ncol(dif)] <- paste0("Significance ", opt$sig)
    }
    #  绘制丰度比(Ratio)分布图
    # ********************************************************************************************
    protein_ratio_pic(logFC = logFC,filepath = paste0(path,"/Ratio_Distribution_",group1,"_vs_",group2,".png"))
    out <- extract_dif(dif, difpath, paste0(group1,"_vs_",group2), fixlength, wb)
    diff_display <- rbind(diff_display, out$one)
    record<-rbind(record, out$two)
  }else{
    # 需要计算significanceA或者B的导出表格，不会形成一些diff_list.txt,cluster.txt,1.txt等文件
    out <- export_dif_sigAB(quant1,quant2,peptide.temp,fixlength,group1,group2,difPath,wb,protein_ratio_pic)
    diff_display <- rbind(diff_display, out$one)
    record<-rbind(record, out$two)
  }
}

#oneway单独列出表格
file_oneway <- paste0(getwd(),"/oneway.txt")
if(file.exists(file_oneway)){
  oneway <- read.table(file_oneway,header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)
  for (i in 1:nrow(oneway)) {
    difPath <- createdir(paste0(getwd(),"/",gsub("\\|","_",oneway[i,1],perl = TRUE),"_oneway","/"))
    quant_v <- c(1:nrow(peptide.temp))
    quant_G <- c(1:nrow(peptide.temp))
    pan_num <- c(1:nrow(peptide.temp))
    tmp <- c(1:nrow(peptide.temp)) # 筛选大于一半通道有值的
    g <- unlist(strsplit(oneway[i,1],"\\|",perl = TRUE))
    for (j in 1:length(g)) {
      quant_t<-Quant[,samples[which(samples[,3] == g[j]),2]]
      quant_num <- apply(quant_t, 1, function(x){return(sum(!is.na(x)))})
      pan_num <- data.frame(pan_num,quant_num,stringsAsFactors = F,check.names = F)
      tmp <- data.frame(tmp,apply(quant_t, 1, function(x){return(sum(!is.na(x))>(length(x)/2))}))
      quant_v <- data.frame(quant_v,quant_t,stringsAsFactors = F,check.names = F)
      quant_t[!is.na(quant_t)] <- g[j]
      quant_G <- data.frame(quant_G,quant_t,stringsAsFactors = F,check.names = F)
    }
    quant_v <- quant_v[,-1]
    quant_G <- quant_G[,-1]
    quant_G[quant_G == "NaN"] <- NA
    pan_num <- pan_num[,-1]
    tmp <- tmp[,-1]
    pvalue<-c()
    post_hoc<-c()
    for (j in 1:nrow(peptide.temp)) {
      if(sum(pan_num[j,]>=2)>=2){
        lamp<-data.frame(x=na.omit(as.numeric(quant_v[j,])),A=factor(na.omit(as.character(quant_G[j,]))),stringsAsFactors = F,check.names = F)
        lamp.acv<-aov(x~A,data = lamp)
        a<-summary(lamp.acv)
        pvalue[j] <- a[[1]]$`Pr(>F)`[1]
        post <- TukeyHSD(lamp.acv)
        result <- ""
        for (n in 1:nrow(post$A)) {
          if(post$A[n,4]<0.05){
            result <- paste(result,row.names(post$A)[n],sep = ";")
          }
        }
        post_hoc[j] <- ifelse(result==""|pvalue[j]>0.05,'NA',substring(result,2))
      }else{
        pvalue[j] <- 1
        post_hoc[j] <- 'NA'
      }
    }
    dif <- data.frame(peptide.temp[,c(1:fixlength)],quant_v,"ANOVA p value"=pvalue,"post-hoc"=post_hoc,stringsAsFactors = F,check.names = F)
    quant_pep <- intersect(which(apply(tmp, 1, function(x){sum(x==TRUE)}) == ncol(tmp)),which(pvalue<0.05))
    dif1 <- dif[quant_pep,]
    #diflist <- apply(dif1, 1, function(x){return(strsplit(x[3],";")[[1]][1])})
    diflist <- unlist(apply(dif1, 1, function(x){return(strsplit(x[3],"; ")[[1]][1])})) %>% unique()
    write.table(diflist,paste0(difPath,"/diff_list.txt"),row.names=F,col.names=F,quote=F)
    record <- rbind(record,c(paste0(gsub("\\|","_",oneway[i,1],perl = TRUE),"_oneway"),"-","-",paste0(length(quant_pep),"(",round(length(quant_pep)/nrow(new_protein),3)*100,")")))
    cluster_path <- createdir(paste0(difPath,"/CLUSTER/"))
    IDs<-c(1:nrow(dif1))
    for (j in 1:nrow(dif1)) {
      #reg.site <- regexpr("\\d+xPhospho \\[.+\\]",dif1$Modifications[j])
      IDs[j]<-paste(strsplit(dif1$`Protein Group Accessions`[j],"; ")[[1]][1],substr(dif1[j,1],5,nchar(dif1[j,1])-4),dif1$Modifications[j],sep = "|")
    }
    cluster <- data.frame(IDs, dif1[,(fixlength+1):(ncol(dif)-2)],stringsAsFactors = F,check.names = F)
    write.table(cluster,file=paste(cluster_path,"/1.txt",sep=""),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    if(IS){
      cluster <- log2(matrix(as.numeric(as.matrix(cluster[,-1])),nrow=nrow(cluster),dimnames=list(dif1[,1],colnames(cluster)[-1])))
    }else{
      cluster <- matrix(as.numeric(as.matrix(cluster[,-1])),nrow=nrow(cluster),dimnames=list(dif1[,1],colnames(cluster)[-1]))
      cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
    }
    cluster <- data.frame(ID=IDs,cluster,stringsAsFactors = F,check.names = F)
    write.table(cluster,file=paste0(cluster_path,"cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    
    # annot <- data.frame(Protein=diflist,dif1[,c("Sequence","Modifications")],dif1[,c(ncol(dif1),ncol(dif1)-1)],stringsAsFactors=FALSE, check.names = FALSE)
    # write.table(annot,paste(difPath,"/1.txt",sep=""),sep='\t',row.names=F,col.names=T,quote=F)
    annot <- data.frame(Protein="p", Sequence="s", Modifications="m", a=0, b="b", stringsAsFactors = FALSE)
    for (j in 1:nrow(dif1)) {
      dif.pros <- strsplit(dif1$`Protein Group Accessions`[j], "; ")[[1]][1]
      annot.per <- data.frame(Protein=dif.pros, Sequence=rep(dif1$Sequence[j], length(dif.pros)), Modifications=rep(dif1$Modifications[j], length(dif.pros)), 
                              a=rep(dif1[j,ncol(dif1)], length(dif.pros)), b=rep(dif1[j,ncol(dif1)-1], length(dif.pros)), stringsAsFactors = FALSE)
      annot <- rbind(annot,annot.per)
    }
    colnames(annot)[(ncol(annot)-1):ncol(annot)] <- colnames(dif1)[c(ncol(dif1),(ncol(dif1)-1))]
    write.table(annot[-1,],paste0(difPath,"1.txt"),sep='\t',row.names=FALSE,col.names=TRUE,quote=FALSE)
    write.table(dif1[,c("Protein Group Accessions", "Modifications in Proteins")], paste0(difPath,"cal_motif.txt"), sep='\t',
                row.names=FALSE,col.names=TRUE,quote=FALSE)   # 为提取motif序列上下调的文件
    
    sheetname<-gsub("\\|","_",as.character(oneway[i,1]),perl = TRUE)
    sheetname <- ifelse(nchar(sheetname)>31,substr(sheetname,1,31),sheetname)
    setwidths <- c(rep(15,fixlength),rep(12,ncol(dif)-fixlength))
    creatsheets(wb,sheetname,setwidths,nrow(dif),ncol(dif))
    addStyle(wb,sheetname,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength+1):(ncol(dif)-2), gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#528B8B"), rows = 1, cols = (ncol(dif)-1):ncol(dif), gridExpand = TRUE,stack=TRUE)
    addStyle(wb, sheetname, createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(dif), gridExpand = TRUE,stack=TRUE)
    writeData(wb,sheet=sheetname,dif,colNames=TRUE,rowNames=FALSE)
  }
}

saveWorkbook(wb,paste(path_excel,"/附件2_修饰肽段显著性差异分析列表.xlsx",sep = ""),overwrite =TRUE)

#添加统计学参数
record <- rbind(record,c("",NA,NA,NA))
record <- rbind(record,c("统计学参数",NA,NA,NA))
record <- rbind(record,c("差异倍数",fc,NA,NA))
record <- rbind(record,c("P值","<0.05",NA,NA))
if(is.null(opt$sig)){
  record <- rbind(record,c("统计学方法","t test",NA,NA))
}else{
  record <- rbind(record,c("统计学方法",paste0("Significance ", opt$sig),NA,NA))
}

wb <- createWorkbook()
addWorksheet(wb, sheet = "样品间相关系数",gridLines = TRUE)
addWorksheet(wb, sheet = "差异统计",gridLines = TRUE)
writeData(wb,sheet = "样品间相关系数",corsamples,colNames=TRUE,rowNames=TRUE)
writeData(wb,sheet = "差异统计",record,colNames=FALSE,rowNames=FALSE)
saveWorkbook(wb,"原始记录.xlsx",overwrite =TRUE)
write.table(record,file="原始记录.txt",sep="\t",na=" ",row.names = FALSE, col.names =FALSE,quote=FALSE)

#绘制差异蛋白展示图
if(nrow(diff_display)!=1){
  write.table(diff_display[-1,],file = paste0(path,"/diff_display.txt"),sep = "\t",row.names = FALSE, col.names =TRUE,quote=FALSE)
  data <- diff_display[-1,]
  rc <- function(x,y){
    a <- max(abs(x),abs(y))
    b <- min(abs(x),abs(y))
    if(a/100>1){
      m <- 100*ceiling(a/100)
      if(ceiling(abs(x)/100)%%4==0){
        n <- ceiling(b/(m/4))*(m/4)
        r <- c(m,n,4,m/4)
      }else{
        n <- ceiling(b/(m/5))*(m/5)
        r <- c(m,n,5,m/5)
      }
    }else{
      m <- 20*ceiling(a/20)
      n <- ceiling(b/20)*20
      r <- c(m,n,4,m/4)
    }
    if(abs(x)>=abs(y)){
      return(r)
    }else{
      return(c(r[2],r[1],r[3],r[4]))
    }
  }
  data$col <- factor(data$col, levels = c("xd","d","xu","u"))
  data$group <- factor(data$group)
  data[data$col=="xd"|data$col=="d",2] <- -data[data$col=="xd"|data$col=="d",2]
  up <- c()
  down <- c()
  for (i in 1:length(levels(data$group))) {
    up <- c(up, sum(data[(data$group==levels(data$group)[i])&(data$col=="xu"|data$col=="u"),2]))
    down <- c(down, sum(data[(data$group==levels(data$group)[i])&(data$col=="xd"|data$col=="d"),2]))
  }
  lim <- rc(min(down),max(up))
  b <- data$seqs
  b[b==0] <- NA
  mb <- seq(-lim[1],lim[2],by=lim[4])
  ling <- (2+lim[1]/(lim[1]+lim[2])*8)/15+0.005
  
  png(filename = paste0(path,"/dif_display.png"),width = 15,height = 8,units ="cm",bg="white",res=300)
  p <- ggplot(data, aes(x= group, y = seqs, fill = col)) +
    geom_bar(stat="identity",width = 0.4) + 
    scale_fill_manual(values = c("#1C86EE","#63B8FF","red","#F08080"))+   #c("#CD3333","#F08080","#458B00","#54FF9F")
    coord_flip() +
    theme(axis.title = element_blank(),
          axis.line.x.top = element_line(size = 0.1),
          axis.text.y = element_blank(),
          axis.line.y = element_blank(),
          axis.line.x.bottom = element_blank(),
          axis.ticks.y = element_blank(),
          axis.ticks.x.bottom = element_blank(),
          axis.text.x.bottom = element_blank(),
          panel.background = element_blank(),
          plot.margin = margin(2, 5, 2, 2, "cm"),
          legend.position = "none") + 
    geom_hline(aes(yintercept=0),colour="#CFCFCF") +
    scale_y_continuous(limits=c(-lim[1],lim[2]),expand = c(0,0),sec.axis = sec_axis(~.*1,breaks = mb,labels = abs(mb)))+
    geom_text(aes(label = abs(b)),size=1.5, position = position_stack(vjust = 0.5),na.rm = TRUE)
  gp <- ggdraw(p) + draw_label("Downregulated",x=ling-0.08,y=0.85,size = 8) + 
    draw_label("Upregulated",x=ling+0.07,y=0.85,size = 8) + 
    annotate("segment",x=ling,y=0.8,xend = ling,yend = 0.9,colour="#CFCFCF") +
    annotate("segment", x=0.8,y=0.25,xend = 0.8,yend = 0.72,colour="#CFCFCF")+
    draw_label("[n]",x=0.76,y=0.71)+
    draw_label("Comparisons",x=0.88,y=0.85,size = 8)+
    geom_rect(aes(xmin=ling-0.15,xmax=ling-0.15+0.015,ymin=0.15,ymax=0.18),fill="#1C86EE")+
    draw_label("FC<0.1",x=ling-0.15+0.05,y=0.17,size = 6)+
    geom_rect(aes(xmin=ling-0.15,xmax=ling-0.15+0.015,ymin=0.1,ymax=0.13),fill="#63B8FF")+
    draw_label(paste0("FC 0.1-", as.character(round(1/fc,3))),x=ling-0.15+0.06,y=0.12,size = 6)+
    geom_rect(aes(xmin=ling+0.1,xmax=ling+0.1+0.015,ymin=0.15,ymax=0.18),fill="red")+
    draw_label("FC>10",x=ling+0.1+0.05,y=0.17,size = 6)+
    geom_rect(aes(xmin=ling+0.1,xmax=ling+0.1+0.015,ymin=0.1,ymax=0.13),fill="#F08080")+
    draw_label(paste0("FC ", as.character(fc),"-10"),x=ling+0.1+0.05,y=0.12,size = 6)
  num <- 1
  for (aa in down) {
    gp <- gp + draw_label(abs(aa),x=0.08,y=(2.12+(num-0.4)/(length(down)+0.2)*3.24)/8,size = 10)
    num <- num +1
  }
  num <- 1
  for (aa in up) {
    gp <- gp + draw_label(abs(aa),x=0.76,y=(2.12+(num-0.4)/(length(up)+0.2)*3.24)/8,size = 10)
    num <- num +1
  }
  num <- 1
  for (aa in levels(data$group)) {
    gp <- gp + draw_label(aa,x=0.87,y=(2.12+(num-0.4)/(length(levels(data$group))+0.2)*3.24)/8,size = 6)
    num <- num +1
  }
  print(gp)
  dev.off()
}
