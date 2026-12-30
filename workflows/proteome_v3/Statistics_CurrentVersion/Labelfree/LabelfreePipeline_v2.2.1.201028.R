# 载入程序包
library(actuar)
library(TeachingDemos) 
library(VennDiagram)
#windowsFonts( RMN=windowsFont("Times New Roman"))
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
library(getopt)
library(RSQLite)
library(plotrix)
library(Mfuzz)
library(ggpubr)
library(ggrepel)

spec <- matrix(
  c("input.path",  "i", 1, "character", "路径,必填",
    "fc", "f", 2, "double",  "差异倍数（不填默认是2）",
    "database",  "d", 2, "character",  "数据库（不填默认是uniprot，填e代表emsenmble数据库，填n代表自建库），如果是uniprot不填就好了",
    "check",  "m", 2, "character",  "中位数校正(不填代表不矫正，填m代表校正)",
    "sig",  "s", 2, "character",  "填A代表用sigA计算p值，填B代表用sigB计算p值，不填就是t.test",
    "help",   "h", 0, "logical",  "This is Help!"),
  byrow=TRUE, ncol=5)
opt <- getopt(spec=spec)
if ( !is.null(opt$help) || is.null(opt$input.path)) {
  cat(getopt(spec, usage=TRUE))
  q(status=1)
}
path <- opt$input.path
setwd(path)
fc <- ifelse(is.null(opt$fc), 2, opt$fc)
database <- ifelse(is.null(opt$database), "uniprot", opt$database)
median_val <- ifelse(is.null(opt$check), FALSE, TRUE)

args <- commandArgs()
script.path <- "/database/proteome/Statistics/CurrentVersion/Labelfree/" #gsub("(--file=)|(LabelfreePipeline_v2.2.1.201028\\.R)","",args[4])

#需要创建的文件夹，并返回变量
createdir <- function(x){
  if(!dir.exists(x))
    dir.create(x)
  return(x)
}
# 输出结果路径设置 
path <- createdir(paste0(getwd(),"/Evaluation/"))
path_excel <- createdir(paste0(getwd(),"/质谱鉴定和定量结果/"))
path_vol <- createdir(paste0(path,"/VolcanoPlot/"))

#需要的一些函数和全局参数
na2null <- function(x){
  x[is.na(x)]=''
  return(x)
}

sty<-createStyle(fontName = "Arial", fontSize = 10)
sty_center<-createStyle(halign="center",valign="center",wrapText=TRUE)

#在创建的excel中添加sheet，输出添加的表格的wb
creatsheets <- function(wb,sheetname,setwidths,totalrow,totalcol){
  addWorksheet(wb, sheetname,gridLines = TRUE)
  addStyle(wb, sheet=sheetname, sty, rows = 1:(totalrow+1), cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheet=sheetname, sty_center, rows = 1, cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  setRowHeights(wb, sheet=sheetname, rows=1, heights=38.25)
  setColWidths(wb,sheet = sheetname,cols =1:totalcol ,widths = setwidths)
}

##定义组合函数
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

#读取相应文件
protein<-read.table("proteinGroups.txt",header=T,sep="\t",fill=TRUE,quote = "",encoding='UTF-8',stringsAsFactors = F,check.names=F)      # 蛋白鉴定表(txt)
peptide<-read.table("peptides.txt",header=T,sep="\t",fill=TRUE,quote = "",encoding='UTF-8',stringsAsFactors = F,check.names=F) 

#读取标记名对应的样品名
samples<-read.table('samples.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)
if(ncol(samples) != 3){
  print("samples.txt need three columns!")
  stop()
}

#提取样品的LFQ强度值
LFQ<-c(1:nrow(protein))   #将标记名变为变量名
LFQnames<-c("LFQ")        #3变量名
for (i in 1:nrow(samples)) {
  LFQ<-data.frame(LFQ,protein[,grep(paste('^',"LFQ intensity ",samples[i,1],'$',sep=""),colnames(protein),fixed=F)],stringsAsFactors=FALSE,check.names=F)
  LFQnames[i+1]<-paste("LFQ intensity ",samples[i,2],sep = "")
}
colnames(LFQ)<-LFQnames
LFQ<-subset(LFQ,select = -LFQ)
LFQ[LFQ==0] <- NA

#污染蛋白指标
Reverse <- protein$Reverse %>% na2null
Contaminant <-  protein[,grep("contaminant",colnames(protein),fixed=FALSE,ignore.case = TRUE)] %>% na2null

#合并表格数据
new_protein <- data.frame(Contaminant=Contaminant,Reverse=Reverse,ProteinGroup=protein$"Protein IDs",FastaHeaders=protein[,grep("Fasta",colnames(protein),fixed=FALSE)],
                          Proteins=protein[,grep("(P|p)roteins",colnames(protein),fixed=FALSE)],Peptides = protein$Peptides,
                          RazorUniquePeptides = protein$'Razor + unique peptides',UniquePeptides = protein$'Unique peptides',Coverage = protein$'Sequence coverage [%]',
                          MolWeight = protein[,grep("weight",colnames(protein),fixed=FALSE)],LFQ,stringsAsFactors = F,check.names = F)
#去除污染蛋白
new_protein <- subset( new_protein,Reverse != "+" & Contaminant!= "+")[,-c(1:2)]
if(TRUE %in% grepl("(^CON)|(^REV)",new_protein$ProteinGroup))
  new_protein <- new_protein[-grep("(^CON)|(^REV)",new_protein$ProteinGroup),]

#提取单个蛋白函数
pro_names<-c()
for (i in 1:nrow(new_protein)) {
  if(grepl('(^>sp\\|)|(^>tr\\|)|(^sp)|(^tr)',new_protein[i,1],perl = T)){
    pro_names[i]<-unlist(strsplit(new_protein[i,1],"|",fixed=TRUE))[2]
  }else if(grepl('(^>pdb\\|)|(^pdb\\|)',new_protein[i,1],perl = T)){
    pro_names[i]<-unlist(strsplit(new_protein[i,1],"|",fixed=TRUE))[2]
  }else if(grepl('(^>pir)|(^>prf\\|)|(^pir)|(^prf)',new_protein[i,1],perl = T)){
    pro_names[i]<-unlist(strsplit(sub('(>prf)|(prf)',"",sub('(>pir)|(pir)',"",new_protein[i,1],perl = T),perl = T)," ",fixed=TRUE))[1]
  }else{
    a<-unlist(strsplit(new_protein[i,1],";",fixed=TRUE))[1]
    if(grepl('^>',new_protein[i,1],perl = TRUE)){
      pro_names[i]<-unlist(strsplit(substr(a,2,nchar(a))," ",fixed=TRUE))[1]
    }else{
      pro_names[i]<-unlist(strsplit(a," ",fixed=TRUE))[1]
    }
  }
}
new_protein <-data.frame(pro_names,new_protein,stringsAsFactors=FALSE,check.names=F)
colnames(new_protein)[1]<-c("Protein")

#uniprot数据库进行查库增加蛋白名称和基因名
protein_name <- c()
genename<-c()
func <- c()
if(database == "uniprot"){
  for (i in 1:length(new_protein$FastaHeaders)) {
    a<-as.character(new_protein$FastaHeaders[i])
    pnum <- regexpr(".+?PE=",a,perl = TRUE)
    F1 <- substr(a,pnum,attr(pnum,"match.length"))
    Fnum<-regexpr(" .+ OS=",F1,perl = TRUE)
    protein_name <- c(protein_name,substr(F1,Fnum+1,Fnum+attr(Fnum,"match.length")-5))
    if(grepl("GN=",F1,fixed = TRUE)){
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
  new_protein <-data.frame(new_protein[,1],protein_name,genename,myfuntions[,2],new_protein[,2:ncol(new_protein)],stringsAsFactors=FALSE,check.names=F)
  colnames(new_protein)[1:4]<-c("Protein","Protein Name","Gene Name","Function") 
}else if(database == "e"){
  for (i in 1:length(new_protein$FastaHeaders)) {
    a<-as.character(new_protein$FastaHeaders[i])
    if(grepl("description:",a,fixed = TRUE)){
      Fnum<-regexpr("description:.+",a,perl = TRUE)
      me <- substr(a,Fnum+12, Fnum+attr(Fnum,"match.length"))
      protein_name <- c(protein_name, sub(" \\[.+$","",me,perl=TRUE))
      if(grepl("gene_symbol:",a,fixed = TRUE)){
        d<-regexpr("gene_symbol:.+? description",a,perl = TRUE)
        dme <- substr(a,d+12, d+attr(d,"match.length"))
        genename<-c(genename,sub(" description:","",dme,perl=TRUE))
      }else{
        genename<-c(genename,"")
      }
    }else{
      protein_name <- c(protein_name, "")
      if(grepl("gene_symbol:",a,fixed = TRUE)){
        d<-regexpr("gene_symbol:.+",a,perl = TRUE)
        dme <- substr(a,d+12, d+attr(d,"match.length"))
        genename<-c(genename, sub(";.+$","",dme,perl=TRUE))
      }else{
        genename<-c(genename,"")
      }
    }
  }
  new_protein <-data.frame(apply(new_protein, 1, function(x){return(strsplit(x[1],"\\.")[[1]][1])}),protein_name,genename,new_protein[,2:ncol(new_protein)],stringsAsFactors=FALSE,check.names=F)
  colnames(new_protein)[1:3]<-c("Protein","Protein Name","Gene Name") 
}

fixlength <- ncol(new_protein)-ncol(LFQ)
#将定量值之前的长度写入文本文件中，以便进行后续 概述_鉴定与定量总览.xlsx中鉴定总览的sheet的标色
write.table(fixlength,"fixlength.txt",row.names=F,col.names=F,quote=F)

#获取定量值
LFQ <- new_protein[,c(grep("LFQ intensity",colnames(new_protein),fixed=FALSE))]
#是否进行中位数校正
if(median_val){
  LFQ <- log2(LFQ)
  Median <- apply(LFQ,2,median,na.rm=TRUE)
  for(i in 1:nrow(LFQ)){
    for(j in 1:ncol(LFQ)){
      LFQ[i,j] <- 2^(LFQ[i,j]/Median[j]*mean(Median,na.rm=TRUE))
    }
  }
  new_protein <- data.frame(new_protein[,1:fixlength],LFQ,stringsAsFactors=FALSE,check.names=F)
}

#计算样品间相关系数
corLFQ<-log2(na.omit(LFQ))
corsamples<-cor(corLFQ,use = "everything",method = "pearson")
colnames(corsamples)<-sub("^LFQ intensity ","",colnames(corsamples))
rownames(corsamples)<-sub("^LFQ intensity ","",rownames(corsamples))

#字符太大无法写入excel单元格的处理,截取32000个字符写入单元格，如果有太长会输出txt文件
longstr<-FALSE
new_protein_longstr<-new_protein
for(i in 1:nrow(new_protein)){
  for (j in 2:6) {
    if(ifelse(is.na(new_protein[i,j]),0,nchar(as.character(new_protein[i,j])))>=32000){
      new_protein[i,j]<-substr(as.character(new_protein[i,j]),1,32000)
      longstr<-TRUE
    }
  }
}
if(longstr)
  write.table(new_protein_longstr,"附件1_蛋白质鉴定列表.txt",row.names=FALSE,col.names=TRUE,sep="\t")

#每一个样品组
group <- levels(as.factor(samples[,3]))
#在附件1中添加是不是定量还是定性的,每个样品组大于一半通道有值的就认为是定量到的，反之就是鉴定到的
has_value <- c() #筛选有值的
for (i in 1:length(group)) {
  LFQ_g <- LFQ[,paste0("LFQ intensity ",samples[which(samples[,3] == group[i]),2])]
  if(!is.data.frame(LFQ_g))
    LFQ_g <- as.data.frame(LFQ_g)
  flag <- which(apply(LFQ_g, 1, function(x){ifelse(sum(!is.na(x))>(length(x)/2),TRUE,FALSE)})==TRUE)
  has_value <- union(has_value,flag)
}
new_protein$"Identified or Quantified" <- rep(NA, nrow(new_protein))
for(i in 1:nrow(new_protein)){
  new_protein$"Identified or Quantified"[i] <- ifelse(i %in% has_value, "Quantified", "Identified")
}

# 生成附件1_蛋白鉴定列表
wb <- createWorkbook() # 创建excel工作簿
setwidths <- ifelse(fixlength>=12,c(rep(10,3),22,45,rep(10,ncol(new_protein)-5)),c(10,22,45,rep(10,ncol(new_protein)-3)))
creatsheets(wb,"proteinGroups",setwidths,nrow(new_protein),ncol(new_protein))
addStyle(wb,"proteinGroups",createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
addStyle(wb,"proteinGroups",createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):(ncol(new_protein) - 1), gridExpand = TRUE,stack=TRUE)
addStyle(wb,"proteinGroups",createStyle(fgFill = "#528B8B"), rows = 1, cols = ncol(new_protein), gridExpand = TRUE,stack=TRUE)
addStyle(wb, "proteinGroups", createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(new_protein), gridExpand = TRUE,stack=TRUE)
writeData(wb,sheet="proteinGroups",new_protein,colNames=TRUE,rowNames=FALSE)
saveWorkbook(wb,paste(path_excel,"附件1_蛋白质鉴定列表.xlsx",sep=""),overwrite =TRUE)
write.table(new_protein[,1],"all_list.txt",row.names=F,col.names=F,quote=F)

#mfuzz
a <- samples
a$V3 <- factor(a$V3, levels = unique(a$V3))
mfuzz.data <- c(1:nrow(new_protein))
if(length(levels(a$V3)) >= 3){
  for (g in levels(a$V3)) {
    if(nrow(a[a[,3] == g,]) > 1){
      mfuzz.data <- data.frame(mfuzz.data, apply(LFQ[,paste0("LFQ intensity ",a[which(a[,3] == g),2])], 1, mean, na.rm = TRUE))
    }else{
      mfuzz.data <- data.frame(mfuzz.data, LFQ[paste0("LFQ intensity ",a[which(a[,3] == g),2])])  
    }
  }
  mfuzz.data <- mfuzz.data[,-1]
  colnames(mfuzz.data) <- levels(a$V3)
  rownames(mfuzz.data) <- new_protein[,1]
  mfuzz.data <- as.matrix(mfuzz.data)
  mfuzz.data <- new("ExpressionSet",exprs = mfuzz.data)
  mfuzz.r <- filter.NA(mfuzz.data, thres=0.5)
  mfuzz.f <-  fill.NA(mfuzz.r,mode="mean")
  tmp <- filter.std(mfuzz.f,min.std=0)
  mfuzz.s <- standardise(tmp)
  m <- mestimate(mfuzz.s)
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
  
  png(filename = paste0(path,'mfuzz.png'),width = 20,height = 20, units = "cm", res = 300)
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

# 生成附件2_肽段鉴定列表
# *****************************************************************************************************************************************************
pep_contaminant <- peptide[,grep("contaminant",colnames(peptide),fixed=FALSE,ignore.case = TRUE)] %>% na2null
pep_reverse <- peptide$"Reverse" %>% na2null
pep_intensity<-peptide$"Intensity"
intensity_name<-c("Intensity")
for (i in 1:nrow(samples)) {
  Q1<-peptide[,grep(paste('^',"Intensity ",samples[i,1],'$',sep=""),colnames(peptide),perl = TRUE)]
  pep_intensity<-data.frame(pep_intensity,Q1,stringsAsFactors=FALSE,check.names=F)
  intensity_name<-c(intensity_name,paste("Intensity ",as.character(samples[i,2]),sep = ""))
}
colnames(pep_intensity)<-intensity_name
new_pep <- data.frame(contaminant=pep_contaminant,reverse=pep_reverse,Sequence=peptide$"Sequence", Length=peptide$"Length", 
                      "Missed cleavages"=pep_misscleavages<-peptide$"Missed cleavages",Mass=peptide$"Mass", Proteins=peptide$"Proteins", 
                      "Leading razor protein"=peptide$"Leading razor protein","Unique (Groups)"=peptide$"Unique (Groups)",
                      Charges=peptide$"Charges",PEP=peptide$"PEP",Score=peptide$"Score",pep_intensity,stringsAsFactors=FALSE,check.names=F)
new_pep <- subset( new_pep,contaminant != "+" & reverse!= "+")[,-c(1:2)]
#字符太大无法写入excel单元格的处理,截取32000个字符写入单元格，如果有太长会输出txt文件
new_pep_longstr<-new_pep
for(i in 1:nrow(new_pep)){
  new_pep$"Proteins"[i]<-substr(new_pep$"Proteins"[i],1,32000)
}
if(longstr)
  write.table(new_pep_longstr,"附件2_肽段鉴定列表.txt",row.names=FALSE,col.names=TRUE,sep="\t")

# 生成附件2_肽段鉴定列表
wb <- createWorkbook() # 创建excel工作簿
setwidths <- c(rep(8.83,5),13,rep(8.83,4),rep(12.75,ncol(new_pep)-10))
creatsheets(wb,"peptides",setwidths,nrow(new_pep),ncol(new_pep))
addStyle(wb,"peptides",createStyle(fgFill = "#575757"), rows = 1, cols = 1:10, gridExpand = TRUE,stack=TRUE)
addStyle(wb,"peptides",createStyle(fgFill = "#4682B4"), rows = 1, cols = 11:ncol(new_pep), gridExpand = TRUE,stack=TRUE)
addStyle(wb, "peptides", createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(new_pep), gridExpand = TRUE,stack=TRUE)
writeData(wb,sheet="peptides",new_pep,colNames=TRUE,rowNames=FALSE)
saveWorkbook(wb,paste(path_excel,"/附件2_肽段鉴定列表.xlsx",sep = ""),overwrite =TRUE)

#绘制定量定性图
#读取相应的spetrum数据
spetrum <- read.table("summary.txt", header = TRUE, sep = '\t', fill = TRUE, quote = "", stringsAsFactors = FALSE, check.names = FALSE)
spetrum.total <- spetrum[which(spetrum[,1] == 'Total'), 22]
spetrum.identity <- spetrum[which(spetrum[,1] == 'Total'), 26]

oringe.num <- c((spetrum.total - spetrum.identity), spetrum.identity, (nrow(new_pep) - sum(new_pep$"Unique (Groups)" == "yes")),
                sum(new_pep$"Unique (Groups)" == "yes"), sum(new_protein$"Identified or Quantified" == "Identified"),
                sum(new_protein$"Identified or Quantified" == "Quantified"))
quan.iden <- data.frame(type = c(rep("Spectrum", 2), rep("Peptides", 2), rep("Proteins", 2)), 
                        num = oringe.num/c(rep(spetrum.total,2), rep(nrow(new_pep),2), rep(sum(oringe.num[5:6]),2))*c(1200, 1200, 800, 800, 400, 400), 
                        col=c("a", "b", "c", "d", "e", "f"), stringsAsFactors = FALSE)
quan.iden$type <- factor(quan.iden$type,levels = quan.iden$type[c(5,3,1)])

#绘图
iden_positon <- 0.377+0.2698333*(1+spetrum.identity/spetrum.total)
p <- ggplot(quan.iden, aes(x= type, y = num, fill = col)) +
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
        plot.margin = margin(1, 1, 1, 2, "cm"),
        legend.position = "none") + 
  scale_y_continuous(expand = c(0,0))+
  scale_x_discrete(expand = c(0,0))
gp <- ggdraw(p) +
  draw_label("Matched",x = 0.407, y = 0.9033, size = 8)+
  draw_label("Unique",x = 0.4002, y = 0.6, size = 8)+
  draw_label("Quantified",x = 0.418, y = 0.295, size = 8)+
  draw_label("Total",x = iden_positon, y = 0.9033, size = 8)+
  draw_label("Total",x = iden_positon, y = 0.6, size = 8)+
  draw_label("Identified",x = iden_positon + 0.02, y = 0.295, size = 8)+
  draw_label(as.character(spetrum.identity),x= 0.407,y=0.725,size = 8)+ 
  #0.35 + (0.2698*spetrum.identity/spetrum.total)
  draw_label(as.character(spetrum.total),x= iden_positon,y=0.725,size = 8)+
  #0.35 + 0.2698*(spetrum.identity/spetrum.total+1)
  draw_label(as.character(oringe.num[4]),x= 0.4002,y=0.42,size = 8)+
  #0.36 + (0.1799*sum(new_pep$"Unique (Groups)" == "yes")/nrow(new_pep))
  draw_label(as.character(sum(oringe.num[3:4])),x= iden_positon,y=0.42,size = 8)+
  #0.36 + 0.1799*(sum(new_pep$"Unique (Groups)" == "yes")/nrow(new_pep)+1)
  draw_label(as.character(oringe.num[6]),x= 0.4000,y=0.115,size = 8)+
  #0.35 + (0.0899*quan.iden$num[6]/sum(quan.iden$num[5:6]))
  draw_label(as.character(sum(oringe.num[5:6])),x= iden_positon,y=0.115,size = 8)
  #0.35 + 0.0899*(quan.iden$num[6]/sum(quan.iden$num[5:6])+1)

png(filename = paste(path,"/Statistic.png",sep=""),width = 12,height = 8,units ="cm",bg="white",res=300)
gp
dev.off()
pdf(paste(path,"/Statistic.pdf",sep=""),width = 8,height = 3)
gp
dev.off()
#输出统计文件
write.table(data.frame(Spectrum=c(spetrum.total, spetrum.identity),peptide=c(nrow(new_pep), sum(new_pep$"Unique (Groups)" == "yes")),
                       protein=c(nrow(new_protein), sum(new_protein$"Identified or Quantified" == "Quantified")),
                       stringsAsFactors = F),file = paste0(path,"Statistic.csv"),sep = ',',col.names = T,row.names = F,quote = F)

#venn图绘制（组内的是每个样品中有值的就认为有值，组内是2-5个重复才画venn，组间是每个样品组中至少一个通道有值就认为该蛋白在该样品组中鉴定到的，作图也是2-5组）
#每组包含的蛋白定量数目进行汇总的变量
total.quant.group <- data.frame(sample = "total", pg = nrow(new_protein),stringsAsFactors=FALSE)

VennPath <- createdir(paste(path,"Venn","/",sep=""))
innerVennPath <- createdir(paste(VennPath,"组内","/",sep=""))
venncolor <- c("#473C8B","#EE4000","#FFA500","#458B00","#9A32CD")
col_dict <- c("#473C8B","#EE4000","#FFA500","#00A08A","#F98400","#85D4E3","#F4B5BD","#9C964A","#CDC08C","#FAD77B",
              "#E6A0C4","#C6CDF7","#D8A499","#7294D4","#009540","#34a7e2", "#ba1723",
              "#f6b130","#94c221")

#花瓣图函数
flower_plot <- function(sample, value, common, start, a, b, ellipse_col, 
                        circle_col = rgb(0, 162, 214, max = 255),
                        circle_text_cex = 1.5){
  par( bty = "n", ann = F, xaxt = "n", yaxt = "n", mar = c(0.01,0.01,0.01,0.01))
  plot(c(0,10),c(0,10),type="n")
  n   <- length(sample)
  deg <- 360 / n
  res <- lapply(1:n, function(t){
    draw.ellipse(x = 5 + cos((start + deg * (t - 1)) * pi / 180), 
                 y = 5 + sin((start + deg * (t - 1)) * pi / 180), 
                 col = ellipse_col[t],
                 border = ellipse_col[t],
                 a = a, b = b, angle = deg * (t - 1))
    text(x = 5 + 2.5 * cos((start + deg * (t - 1)) * pi / 180),
         y = 5 + 2.5 * sin((start + deg * (t - 1)) * pi / 180),
         value[t]
    )
    if(deg * (t - 1) < 180 && deg * (t - 1) > 0 ){
      text(x = 5 + 3.3 * cos((start + deg * (t - 1)) * pi / 180),
           y = 5 + 3.3 * sin((start + deg * (t - 1)) * pi / 180),
           sample[t],
           srt = deg * (t - 1) - start,
           adj = 1,
           cex = circle_text_cex
      )
    }else{
      text(x = 5 + 3.3 * cos((start + deg * (t - 1)) * pi / 180),
           y = 5 + 3.3 * sin((start + deg * (t - 1)) * pi / 180),
           sample[t],
           srt = deg * (t - 1) + start,
           adj = 0,
           cex = circle_text_cex
      )
    }			
  })
  draw.circle(x = 5, y = 5, r = 1.5, col = circle_col, border = circle_col)
  text(x=5,y=5, common)
}

#花瓣图数值计算函数(组内)
get.flower.innner <- function(set, protein){
  labels <- c()
  nums <- c()
  get.common <- c()
  for (i in 1:ncol(set)) {
    labels <- c(labels, sub("LFQ intensity ","",colnames(set)[i]))
    nums <- c(nums, length(setdiff(as.vector(protein[!is.na(set[,i])]),
                                   protein[unlist(apply(set[,-i], 1, function(x){return(sum(is.na(x))!=length(x))}))])))
    if(i == 1){
      get.common <- as.vector(protein[!is.na(set[,i])])
    }else{
      get.common <- intersect(get.common, as.vector(protein[!is.na(set[,i])]))
    }
  }
  flower_plot(labels, nums, length(get.common), 90, 0.5, 2,ellipse_col=col_dict[1:ncol(set)])
}

#组内venn绘制函数
innervenn <- function(set,mname,mpro,path,venncolor,group){
  tprolist <- c(1:nrow(set))
  for (i in 1:ncol(set)) {
    flag <- which(is.na(set[,i]))
    if(length(flag) > 0){
      prolist <- c(mpro[-flag],rep(NA,length(flag)))     
    }else{
      prolist<- mpro
    }
    tprolist <- data.frame(tprolist,prolist,stringsAsFactors = F)
  }
  tprolist <- tprolist[,-1]
  margin_dis <- ifelse(nchar(mname[1])>12,0.1,0.05)
  venn <- venn.diagram(as.list(tprolist),category.names=mname,lwd=1,lty=2,cat.cex=2,cex=2,col=venncolor[1:ncol(set)],fill=venncolor[1:ncol(set)],cat.col=venncolor[1:ncol(set)],reverse=TRUE,filename =NULL,margin=margin_dis,na="remove",scaled=F)
  png(filename =paste(path,"/venn_",enc2native(group),".png",sep="") ,width = ifelse(ncol(set)>=3,25,18),height = ifelse(ncol(set)>=3,25,18),units ="cm",bg="white",res=300) 
  grid.draw(venn)
  dev.off()
}
for (i in 1:length(group)) {
  set <- new_protein[,paste0("LFQ intensity ",samples[which(samples[,3] == group[i]),2])]
  if(is.data.frame(set)){
    SampleName <- sub("LFQ intensity ","",colnames(set))
    ag <- data.frame(sample = SampleName, pg = apply(set, 2 ,function(x){return(length(x)-sum(is.na(x)))}), stringsAsFactors=FALSE)
    if(length(SampleName)<=5&length(SampleName)>=2){
      innervenn(set = set,mname = SampleName, mpro = new_protein[,1],path = paste(VennPath,"组内",sep="/"),venncolor = venncolor,group = group[i])
    }else{
      png(filename =paste0(VennPath,"/组内","/venn_",enc2native(group[i]),".png") ,width = 15,height = 15,units ="cm",bg="white",res=300) 
      get.flower.innner(set, new_protein[,1])
      dev.off()
      pdf(file =paste0(VennPath,"/组内","/venn_",enc2native(group[i]),".pdf") ,width = 10,height = 10) 
      get.flower.innner(set, new_protein[,1])
      dev.off()
    }
  }else{
    ag <- data.frame(sample = samples[which(samples[,3] == group[i]),2], pg = length(set) - sum(is.na(set)), stringsAsFactors=FALSE)
  }
  total.quant.group <- rbind(total.quant.group, ag)
}

#形成每组包含的蛋白定量数目进行汇总的文件
write.table(total.quant.group,"Quantified.txt",sep="\t",row.names=F,col.names=TRUE,quote=F)

#花瓣图数值计算函数(组间)
get.flower.outer <- function(set,VennPath){
  labels <- c()
  nums <- c()
  get.common <- c()
  for (i in 1:ncol(set)) {
    labels <- c(labels, colnames(set)[i])
    nums <- c(nums, length(setdiff(as.vector(na.omit(set[,i])),as.list(set[,-i]) %>% unlist() %>% na.omit() %>% unique())))
    if(i == 1){
      get.common <- as.vector(na.omit(set[,i]))
    }else{
      get.common <- intersect(get.common, as.vector(na.omit(set[,i])))
    }
  }
  png(filename =paste0(VennPath,"/",ncol(set),"-Set-Venn.png") ,width = 15,height = 15,units ="cm",bg="white",res=300)
  flower_plot(labels, nums, length(get.common), 90, 0.5, 2,ellipse_col=col_dict[1:ncol(set)])
  dev.off()
  pdf(file =paste0(VennPath,"/",ncol(set),"-Set-Venn.pdf"),width = 10,height = 10)
  flower_plot(labels, nums, length(get.common), 90, 0.5, 2,ellipse_col=col_dict[1:ncol(set)])
  dev.off()
  result <- data.frame(overlap = get.common,stringsAsFactors = FALSE)
  for (i in 1:ncol(set)) {
    result <- data.frame(result, c(setdiff(as.vector(na.omit(set[,i])),as.list(set[,-i]) %>% unlist() %>% na.omit() %>% unique()),
                                   rep(NA,nrow(result)-nums[i])),stringsAsFactors = FALSE)
    colnames(result)[ncol(result)] <- paste0(colnames(set)[i],'_uniq')
  }
  write.table(result,file=paste0(path,"/",ncol(set),"-Set-Venn.csv"),sep=",",na=" ",row.names = FALSE, col.names = TRUE)
}
# 组间Venn绘制函数
# ****************************************************************************************************************************************************
VennPipe <- function(set,path,group,venncolor){
  margin_dis <- ifelse(max(nchar(group))>12,0.1,0.05)
  if(length(group)==2){
    venn <- venn.diagram(as.list(set),category.names=group,lwd=1,lty=2,cat.cex=2,cex=2,cat.pos=0,col=venncolor[1:length(group)],fill=venncolor[1:length(group)],cat.col=venncolor[1:length(group)],reverse=TRUE,filename =NULL,margin=0.1,na="remove",scaled=F)
  }else{
    venn <- venn.diagram(as.list(set),category.names=group,lwd=1,lty=2,cat.cex=2,cex=2,col=venncolor[1:length(group)],fill=venncolor[1:length(group)],cat.col=venncolor[1:length(group)],reverse=TRUE,filename =NULL,margin=0.1,na="remove",scaled=F)
  }
  png(filename =paste0(path,"/",length(group),"-Set-Venn.png") ,width = ifelse(length(group)>=3,25,18),height = ifelse(length(group)>=3,25,18),units ="cm",bg="white",res=300) 
  grid.draw(venn)
  dev.off()
  colnames(set) <- group
  resultout <- get.venn.partitions(as.list(set),force.unique = TRUE)
  result <- c(1:nrow(set))
  outname <- c("result")
  for (i in 1:nrow(resultout)) {
    d <- na.omit(resultout[i,"..values.."][[1]])
    ou <- ifelse(sum(as.vector(resultout[i,1:length(group)]==TRUE))==ncol(set),'overlap','uniq')
    outname <- c(outname,paste0(paste(colnames(resultout)[which(resultout[i,1:length(group)]==TRUE)],collapse = '_'),"_",ou))
    d <- c(d,rep(NA,nrow(set)-length(d)))
    result <- data.frame(result,d,stringsAsFactors = F)
  }
  names(result) <- outname
  result <- result[,-1]
  write.table(result,file=paste0(path,"/",length(group),"-Set-Venn.csv"),sep=",",na=" ",row.names = FALSE, col.names = TRUE)
}
VennPath_out <- createdir(paste(VennPath,"组间",sep="/"))
set <- data.frame(set=new_protein[,1],stringsAsFactors = F)
for (i in 1:length(group)) {
  LFQ_g<-LFQ[,paste0("LFQ intensity ",samples[which(samples[,3] == group[i]),2])]
  if(!is.data.frame(LFQ_g)){
    LFQ_g<-as.data.frame(LFQ_g)
    colnames(LFQ_g) <- paste0("LFQ intensity ",samples[which(samples[,3] == group[i]),2])
  }
  flag <-which(apply(LFQ_g, 1, function(x){ifelse((length(x)-sum(is.na(x)))>=1,TRUE,FALSE)})==TRUE)
  set <- data.frame(set,c(new_protein[flag,1],rep(NA,nrow(LFQ_g)-length(flag))),stringsAsFactors = F)
  colnames(set)[ncol(set)] <- group[i]
}
set <- set[,-1]
if(length(group)<=5&length(group)>=2){
  VennPipe(set=set,path = VennPath_out,group = group,venncolor=venncolor)
}else if(length(group)>5){
  get.flower.outer(set=set, VennPath = VennPath_out)
}
log<-list.files(getwd(),pattern="log")
file.remove(log)

# Andromeda Score Distribution
# *****************************************************************************************************************
Score<-peptide$Score 
break.points <- c(seq(0,max(Score,na.rm=TRUE),by=20),Inf)
label <- levels(cut(Score,break.points))  
# 绘制频率表
Frequency <- table(cut(Score,break.points))     # 频数表
Freq <- prop.table(Frequency)*100               # 频率表,prop.table()函数可将频数转化为频率 
x <- data.frame(label,as.vector(Frequency),as.vector(Freq) ,cumsum(as.vector(Freq)),type=rep("Andromeda Score Distribution",length(Frequency)),stringsAsFactors = F)
colnames(x) <- c("Label","Frequency","Freq","Cumulative_Freq","type") #标签，频数，频率，累积频率
x$Label <- factor(x$Label,levels = x$Label)
QC <-100-round(x[grep(",60]",x[,1],fixed=TRUE),4],2)
Median <- round(median(Score,na.rm=TRUE),2)

# 绘图
p1 <- ggplot(x,aes(x=Label,y=Frequency))+geom_bar(stat = "identity",fill="grey")+ theme_bw() +
  labs(x="Andromeda Score",y="The Number of Peptides")+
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
  annotate("text",x="(100,120]",y=max(x$Frequency)*1.06,label=paste("Percentage =",QC,"%(Score>60)",sep=""))+
  annotate("text",x="(80,100]",y=max(x$Frequency)*1.13,label=paste("Median Score = ",Median,sep=""))
p2 <- ggplot(x,aes(x=Label,y=Cumulative_Freq, group = 1)) + geom_line(color="red") + geom_point(color="red")+
  labs(x="Andromeda Score",y="The Percentage of Peptides")+ theme_bw() +
  theme(
    plot.margin = unit(c(1,2,1,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.title.y = element_text(size = 13,vjust = 5),
    axis.text.y = element_text(size = 11, family = ""),
    axis.line.y = element_line(size = 0.5)
  )+
  scale_y_continuous(expand = c(0,0),limits = c(0,max(x$Cumulative_Freq)*1.2),breaks = c(0,25,50,75,100),labels = c("0%","25%","50%","75%","100%"))
png(filename = paste(path,"Andromeda_Score_Distribution.png",sep=""),width = 23,height = 16,units ="cm",bg="white",res=300)
ggplot2.two_y_axis(p1,p2)
dev.off()
pdf(paste(path,"Andromeda_Score_Distribution.pdf",sep=""),width = 13,height = 9)
ggplot2.two_y_axis(p1,p2)
dev.off()
annot <-paste("Median Score = ",Median,"\n","Percentage =",QC,"% (Score>60)",sep="")
write.table(annot,paste0(path,"PeptideScore.txt"),row.names=FALSE,col.names=FALSE,sep=",")

# Mass Error Distribution
# ********************************************************************************************************************
evidence<-read.table("evidence.txt",header=T,sep="\t",fill=TRUE,quote = "",encoding='UTF-8',check.names=F)                      # 肽段鉴定表
mass_error <- tryCatch({
data.frame(MassError=evidence$'Mass Error [ppm]',Score=evidence$Score,type=rep("Mass Error Distribution",nrow(evidence)),stringsAsFactors = F)
},error = function(e){data.frame(MassError=evidence$`Mass error [ppm]`,Score=evidence$Score,type=rep("Mass Error Distribution",nrow(evidence)),stringsAsFactors = F)},finally = {})
mass_error <- na.omit(mass_error)
mass_error <- mass_error[(-30<mass_error$MassError & mass_error$MassError<30),]
#设置x轴的坐标值
xnum <- ifelse(max(abs(mass_error$MassError))<10,10,max(abs(mass_error$MassError))*1.2)
png(filename =paste(path,"mass_error_distribution.png",sep=""),width = 23,height = 12,units ="cm",bg="white",res=300)
ggplot(data = mass_error,aes(x=MassError,y=Score)) + geom_point(col="grey") +
  labs(x="Mass Error(ppm)", y="Peptide Scores")+
  theme_bw()+
  theme(
    plot.margin = unit(c(2,2,2,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.title.x = element_text(size = 13,vjust = -5),
    axis.title.y = element_text(size = 13,vjust = 8),
    strip.text = element_text(size = 13)
  ) +
  scale_x_continuous(limits = c(-xnum,xnum))+
  facet_grid(cols = vars(type), scales = "free", space = "free")
dev.off()
pdf(paste(path,"mass_error_distribution.pdf",sep=""),width = 8,height = 4)
ggplot(data = mass_error,aes(x=MassError,y=Score)) + geom_point(col="grey") +
  labs(x="Mass Error(ppm)", y="Peptide Scores")+
  theme_bw()+
  theme(
    plot.margin = unit(c(2,2,2,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.title.x = element_text(size = 13,vjust = -5),
    axis.title.y = element_text(size = 13,vjust = 8),
    strip.text = element_text(size = 13)
  ) +
  scale_x_continuous(limits = c(-xnum,xnum))+
  facet_grid(cols = vars(type), scales = "free", space = "free")
dev.off()

# Molecular Weight Distribution
# *****************************************************************************************************************
MW <- new_protein$MolWeight
break.points <- c(seq(0,200,by=10),Inf)
Frequency <- table(cut(MW,break.points))
label <- levels(cut(MW,break.points))  
Frequency <- table(cut(MW,break.points))        # 频数表
Freq <- prop.table(Frequency)*100               # 频率表,prop.table()函数可将频数转化为频率 
x <- data.frame(label,as.vector(Frequency),as.vector(Freq),cumsum(as.vector(Freq)),type=rep("Molecular Weight Distribution",length(Frequency)),stringsAsFactors = F)
colnames(x) <- c("Label","Frequency","Freq","Cumulative_Freq","type")
x$Label <- factor(x$Label,levels = x$Label)
# 绘图
p1 <- ggplot(x,aes(x=Label,y=Frequency))+geom_bar(stat = "identity",fill="grey")+ theme_bw() +
  labs(x="Molecular(kDa)",y="The Number of Proteins")+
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
p2 <- ggplot(x,aes(x=Label,y=Cumulative_Freq, group = 1)) + geom_line(color="red") + geom_point(color="red")+
  labs(x="Molecular(kDa)",y="The Percentage of Proteins")+ theme_bw()+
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
pdf(paste(path,"Molecular_Weight_Distribution.pdf",sep=""),width = 7,height = 4)
ggplot2.two_y_axis(p1,p2)
dev.off()

# Peptide Length Distribution
# ********************************************************************************************************************
SeqLen <- nchar(as.character(peptide$Sequence) )                       # 获取每条肽段序列长度存入变量SeqLen
break.points <-c(seq(1,max(SeqLen,na.rm=TRUE),by=2),Inf)        
label <- levels(cut(SeqLen,break.points))
Frequency <- table(cut(SeqLen,break.points))
Freq <- prop.table(Frequency)*100
x <- data.frame(lab=label,freq=as.vector(Freq),type=rep("Peptide Length Distribution",length(label)),stringsAsFactors = F)
x$lab <- factor(x$lab,levels = x$lab[1:nrow(x)])
# 绘图
png(filename = paste(path,"Peptide_Length_Distribution.png",sep=""),width = 23,height = 12,units ="cm",bg="white",res=300)
ggplot(data=x,aes(x=lab,y=freq))+geom_bar(stat = "identity",fill="grey")+
  labs(x="The Length of the peptides in Amino Acids", y="The Percentage of Peptides")+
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
  scale_y_continuous(expand = c(0, 0),limits = c(0,max(x$freq)*1.1),breaks = seq(0,ceiling(max(x$freq)),by=ceiling(ceiling(max(x$freq))/5)),labels = paste0(as.character(seq(0,ceiling(max(x$freq)),by=ceiling(ceiling(max(x$freq))/5))),"%"))+
  facet_grid(cols = vars(type), scales = "free", space = "free")
dev.off()
pdf(paste(path,"Peptide_Length_Distribution.pdf",sep=""),width = 9,height = 5)
ggplot(data=x,aes(x=lab,y=freq))+geom_bar(stat = "identity",fill="grey")+
  labs(x="The Length of the peptides in Amino Acids", y="The Percentage of Peptides")+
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
  scale_y_continuous(expand = c(0, 0),limits = c(0,max(x$freq)*1.1),breaks = seq(0,ceiling(max(x$freq)),by=ceiling(ceiling(max(x$freq))/5)),labels = paste0(as.character(seq(0,ceiling(max(x$freq)),by=ceiling(ceiling(max(x$freq))/5))),"%"))+
  facet_grid(cols = vars(type), scales = "free", space = "free")
dev.off()

# Protein Sequence Coverage Distribution
# ********************************************************************************************************************
Coverage <- new_protein$Coverage
break.points <- seq(0,100,by=5)
Frequency <- table(cut(Coverage,break.points))
label <- levels(cut(Coverage,break.points))
x <- data.frame(lab = label, freq = as.vector(Frequency), type=rep("Peptide Coverage Distribution",length(label)),stringsAsFactors = F)
x$lab <- factor(x$lab,levels = x$lab[1:nrow(x)])
# 绘图
png(filename =  paste(path,"Protein_Sequence_Coverage_Distribution.png",sep=""),width = 23,height = 12,units ="cm",bg="white",res=300)
ggplot(data=x,aes(x=lab,y=freq))+geom_bar(stat = "identity",fill="grey")+
  labs(x="Peptide Coverage(%)", y="The Number of Proteins")+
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
  scale_y_continuous(expand = c(0, 0),limits = c(0,max(x$freq)*1.2))+
  facet_grid(cols = vars(type), scales = "free", space = "free")
dev.off()
pdf(paste(path,"Protein_Sequence_Coverage_Distribution.pdf",sep=""),width = 9,height = 5)
ggplot(data=x,aes(x=lab,y=freq))+geom_bar(stat = "identity",fill="grey")+
  labs(x="Peptide Coverage(%)", y="The Number of Proteins")+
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
  scale_y_continuous(expand = c(0, 0),limits = c(0,max(x$freq)*1.2))+
  facet_grid(cols = vars(type), scales = "free", space = "free")
dev.off()

# Peptide Count Distribution
# ********************************************************************************************************************
pepCount<-new_protein$Peptides
break.points <- c(0:20,Inf)
Frequency <- table(cut(pepCount,break.points))
label <- levels(cut(pepCount,break.points))
Freq <- prop.table(Frequency)*100                
x <- data.frame(label,as.vector(Frequency),as.vector(Freq),cumsum(as.vector(Freq)),type=rep("Peptide Count Distribution",length(Frequency)),stringsAsFactors = F)
colnames(x) <- c("Label","Frequency","Freq","Cumulative_Freq","type")
x$Label <- factor(x$Label,levels = x$Label)
# 绘图
p1 <- ggplot(x,aes(x=Label,y=Frequency))+geom_bar(stat = "identity",fill="grey")+ theme_bw() +
  labs(x="Peptide Counts",y="The Number of Proteins")+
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
p2 <- ggplot(x,aes(x=Label,y=Cumulative_Freq, group = 1)) + geom_line(color="red") + geom_point(color="red")+theme_bw()+
  labs(x="Peptide Counts",y="The Percentage of Proteins")+
  theme(
    plot.margin = unit(c(1,2,1,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.title.y = element_text(size = 13,vjust = 5),
    axis.text.y = element_text(size = 11, family = ""),
    axis.line.y = element_line(size = 0.5)
  )+
  scale_y_continuous(expand = c(0,0),limits = c(0,max(x$Cumulative_Freq)*1.1),breaks = c(0,25,50,75,100),labels = c("0%","25%","50%","75%","100%"))
png(filename = paste(path,"Peptide_Count_Distribution.png",sep=""),width = 23,height = 16,units ="cm",bg="white",res=300)
ggplot2.two_y_axis(p1,p2)
dev.off()
pdf(paste(path,"Peptide_Count_Distribution.pdf",sep=""),width = 9,height = 5)
ggplot2.two_y_axis(p1,p2)
dev.off()

# 生成附件3_蛋白质定量和差异分析列表
# ******************************************************************************************
#丰度比(Ratio)函数
protein_ratio_pic <- function(logFC,filepath){
  Xlim <- ceiling(max(abs(range(logFC,na.rm=TRUE))))  # 确定坐标轴范围,取整函数:ceiling()是上取; floor()是下取
  pratio <- data.frame(lab=factor(levels(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1))),levels = levels(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1)))), #横坐标
                       freq=as.vector(table(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1)))), #频数
                       type=rep("Protein Ratio Distribution",length(seq(-Xlim,Xlim+0.1,by=0.1))-1),stringsAsFactors = F)
  stick <- -Xlim 
  tmp <- -Xlim
  for (i in 1:10){
    tmp <- tmp + Xlim/5
    A<-rep(" ",Xlim*2-1)
    stick <- c(stick,A,round(tmp,1))
  }
  png(filename = filepath,width = 23,height = 12,units ="cm",bg="white",res=300)
  p <- ggplot(pratio,aes(x=lab,y=freq)) + geom_bar(stat = "identity",fill="grey",width = 0.5)+
    theme_bw()+
    labs(x=paste("log2(",group1,"/",group2,")",sep=""),y="The Number of Proteins")+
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
  system(paste0(script.path, "significanceAB/cala_SigAB.exe ", path, " ", type))
  sig <- read.table(paste0(path, "/result_sig", type, ".txt"), header = FALSE, sep = '\t',quote = "",stringsAsFactors = FALSE)[,1]
  return(sig)
}

#差异输出
extract_dif <- function(dif, uniq, uniq_quantify_flag_up, uniq_quantify_flag_down, difpath, groupvs, fixlength, wb){
  #排序
  dif1 <- subset(dif,(dif[,ncol(dif)-1]>fc|dif[,ncol(dif)-1]<(1/fc))&dif[,ncol(dif)]<0.05)
  dif1 <- dif1[order(-dif1[,ncol(dif1)-1]),]
  len1 <- nrow(subset(dif1,dif1[,ncol(dif1)-1]>fc))
  len2 <- nrow(dif1)-len1
  dif <- rbind(dif1,subset(dif,dif[,ncol(dif)-1]<=fc&dif[,ncol(dif)-1]>=(1/fc)&dif[,ncol(dif)]<0.05),subset(dif,dif[,ncol(dif)]>=0.05))
  write.table(c(dif1[,1],uniq[,1]),paste(difPath,"diff_list.txt",sep=""),row.names=F,col.names=F,quote=F) #输出diff_list
  
  #形成diff_display
  zj <- data.frame(group=rep(groupvs,4),seqs=c(length(which(dif1[,ncol(dif1)-1]>10)),length(which(dif1[,ncol(dif1)-1]<10&dif1[,ncol(dif1)-1]>fc))
                                                                    ,length(which(dif1[,ncol(dif1)-1]>0.1&dif1[,ncol(dif1)-1]<1/fc)),length(which(dif1[,ncol(dif1)-1]<0.1))),
                   col=c("xu","u","d","xd"))
  
  #cluster输出
  cluster_path <- createdir(paste0(difPath,"/CLUSTER/"))
  if(nrow(dif1)<5){
    write.table("差异蛋白数目少，无法进行聚类分析",paste(cluster_path,"/备注.txt",sep=""),row.names=F,col.names=F,quote=F)
  }else{
    cluster <- dif1[,c(1,grep("LFQ intensity ",colnames(dif1)))]
    colnames(cluster) <- c("ID",sub("LFQ intensity ","",colnames(cluster)[-1]))
    write.table(cluster,file=paste(cluster_path,"/1.txt",sep=""),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    if(ncol(cluster) == 3){
      med <- apply(cluster[,-1], 2, median, na.rm=TRUE)
      cluster_result <- data.frame(cluster[,1], log2(cluster[,2]/med[1]), log2(cluster[,3]/med[2]), stringsAsFactors = FALSE)
      colnames(cluster_result) <- colnames(cluster)
      cluster <- cluster_result
    }else{
      cluster <- matrix(as.numeric(as.matrix(cluster[,-1])),nrow=nrow(cluster),dimnames=list(dif1[,1],colnames(cluster)[-1]))
      cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
      cluster <- data.frame(ID=dif1[,1],cluster,stringsAsFactors = F,check.names = F)
    }
    write.table(cluster,file=paste0(cluster_path,"cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
  }
  
  #annot输出
  annot_dif <- dif1[,c(1,(ncol(dif1)-1):ncol(dif1))]
  annot_uniq <- data.frame(uniq[,1],foldchange=c(rep("up",length(uniq_quantify_flag_up)),rep("down",length(uniq_quantify_flag_down))),
                           pvalue=rep("-",nrow(uniq)),stringsAsFactors = F,check.names = F)
  colnames(annot_uniq) <- colnames(annot_dif)
  annot <- rbind(annot_dif,annot_uniq)
  write.table(annot,paste0(difPath,"1.txt"),sep='\t',row.names=F,col.names=T,quote=F)
  
  #生成差异sheetl
  #标色参数
  sty1<-createStyle(fgFill="red")
  sty2<-createStyle(fgFill="#92D050")
  sheet_width <- c(rep(12, fixlength), rep(15, ncol(dif) - fixlength))
  sheetname1<-paste(groupvs,"显著性差异分析",sep="")
  sheetname1 <- ifelse(nchar(sheetname1)>31,substr(sheetname1,1,31),sheetname1)
  creatsheets(wb,sheetname1,sheet_width,nrow(dif),ncol(dif))
  addStyle(wb,sheetname1,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname1,createStyle(fgFill = "#4682B4"), rows = 1, cols = grep("LFQ intensity ", colnames(dif)), gridExpand = TRUE,stack=TRUE)
  if(TRUE %in% grepl("average", colnames(dif)))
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
  
  #形成有无sheet
  sheetname2 <- paste0(groupvs,"有无差异分析")
  sheetname2 <- ifelse(nchar(sheetname2)>31,substr(sheetname2,1,31),sheetname2)
  sheet_width <- c(rep(12, fixlength), rep(15, ncol(uniq) - fixlength))
  creatsheets(wb,sheetname2,sheet_width,nrow(uniq),ncol(uniq))
  addStyle(wb,sheetname2,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname2,createStyle(fgFill = "#4682B4"), rows = 1, cols = grep("LFQ intensity ", colnames(uniq)), gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheetname2, createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(uniq), gridExpand = TRUE,stack=TRUE)
  #标色
  if(length(uniq_quantify_flag_up)==0&length(uniq_quantify_flag_down)!=0){
    addStyle(wb, sheet=sheetname2, sty2, rows = 2:(length(uniq_quantify_flag_down)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
  }
  if(length(uniq_quantify_flag_up)!=0&length(uniq_quantify_flag_down)==0){
    addStyle(wb, sheet=sheetname2, sty1, rows = 2:(length(uniq_quantify_flag_up)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
  }
  if(length(uniq_quantify_flag_up)!=0&length(uniq_quantify_flag_down)!=0){
    addStyle(wb, sheet=sheetname2, sty1, rows = 2:(length(uniq_quantify_flag_up)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
    addStyle(wb, sheet=sheetname2, sty2, rows = (length(uniq_quantify_flag_up)+2):(length(uniq_quantify_flag_down)+length(uniq_quantify_flag_up)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
  }
  #写入数据
  writeData(wb,sheet=sheetname2,uniq,colNames=TRUE,rowNames=FALSE)
  #记录差异蛋白的一些情况，占总蛋白的百分数
  record<-c(groupvs,paste0(len1,"(",round(len1/nrow(new_protein),3)*100,")"),paste0(len2,"(",round(len2/nrow(new_protein),3)*100,")"),
                         paste0(len1+len2,"(",round((len1+len2)/nrow(new_protein),3)*100,")"),length(uniq_quantify_flag_up),length(uniq_quantify_flag_down))
  return(list(one = zj, two = record))
}

#输出计算sigA或sigB的差异比较组的函数
export_dif_sigAB <- function(LFQ_1,LFQ_2,new_protein,fixlength,group1,group2,path,wb,protein_ratio_pic){
  remove_flag <- union(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))>=(length(x)/2))})==TRUE),
                       which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))>=(length(x)/2))})==TRUE))
  #有无差异的输出
  uniq_quantify_flag_up <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE),
                                     which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))==length(x))})==TRUE))
  uniq_quantify_flag_down <- intersect(which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE),
                                       which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))==length(x))})==TRUE))
  uniq_quantify_flag <- union(uniq_quantify_flag_up, uniq_quantify_flag_down)
  #定量表的输出
  export_quantify <- new_protein[-remove_flag,1:fixlength]
  if(ncol(LFQ_1)!=1){
    export_quantify <- data.frame(export_quantify,LFQ_1[-remove_flag,],apply(LFQ_1[-remove_flag,],1,mean,na.rm=TRUE),stringsAsFactors = F,check.names = F)
    colnames(export_quantify)[(fixlength+1):ncol(export_quantify)] <- c(colnames(LFQ_1),paste0("average ",group1))
  }else{
    export_quantify <- data.frame(export_quantify,LFQ_1[-remove_flag,],stringsAsFactors = F,check.names = F)
    colnames(export_quantify)[ncol(export_quantify)] <- colnames(LFQ_1)
  }
  averagenum1 <- ncol(export_quantify)
  if(ncol(LFQ_2)!=1){
    export_quantify <- data.frame(export_quantify,LFQ_2[-remove_flag,],apply(LFQ_2[-remove_flag,],1,mean,na.rm=TRUE),stringsAsFactors = F,check.names = F)
    colnames(export_quantify)[(ncol(export_quantify)-ncol(LFQ_2)):ncol(export_quantify)] <- c(colnames(LFQ_2),paste0("average ",group2))
  }else{
    export_quantify <- data.frame(export_quantify,LFQ_2[-remove_flag,],stringsAsFactors = F,check.names = F)
    colnames(export_quantify)[ncol(export_quantify)] <- colnames(LFQ_2)
  }
  averagenum2 <- ncol(export_quantify)
  export_quantify$foldchange <- export_quantify[,averagenum1]/export_quantify[,averagenum2]
  colnames(export_quantify)[ncol(export_quantify)] <- paste0(group1,'/',group2)
   # 绘制丰度比(Ratio)分布图
  logFC <- log2(export_quantify[,ncol(export_quantify)])
  protein_ratio_pic(logFC = logFC,filepath = paste0(getwd(),"/Evaluation/Ratio_Distribution_",group1,"_vs_",group2,".png"))
  
  #计算sigA或者B
  total <- data.frame(LFQ_1[-remove_flag,],LFQ_2[-remove_flag,],stringsAsFactors = F,check.names = F)
  sig <- calc.sigAB(apply(total, 1, sum, na.rm=TRUE), as.data.frame(export_quantify[,ncol(export_quantify)]), opt$sig, path)
  export_quantify$sig <- sig
  colnames(export_quantify)[ncol(export_quantify)] <- paste0("Significance ", opt$sig)
  dif <- export_quantify
  rm(export_quantify)
  uniq<- data.frame(new_protein[uniq_quantify_flag,1:fixlength],LFQ_1[uniq_quantify_flag,],LFQ_2[uniq_quantify_flag,],stringsAsFactors = F,check.names = F)
  colnames(uniq)[(fixlength+1):ncol(uniq)] <- c(colnames(LFQ_1),colnames(LFQ_2))
  result <- extract_dif(dif, uniq, uniq_quantify_flag_up, uniq_quantify_flag_down, difpath, paste0(group1,"_vs_",group2), fixlength, wb)
  return(result)
}

groupVs<-read.table('groupvs.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",stringsAsFactors = FALSE,check.names = TRUE)  #读取需要生信分析的差异组数
record<-c("group","Increased(%)","Decreased(%)","all(%)","presence","absence")  #存储各个比较组的差异蛋白数目和各个比较组的相关系数
#形成diff_display.png的准备数据
diff_display <- data.frame(group="group",seqs=1,col="a")
wb<-createWorkbook()
for (i in 1:nrow(groupVs)) {
  difPath<-createdir(paste(getwd(),"/",groupVs[i,1],"/",sep=""))
  group1<-unlist(strsplit(groupVs[i,1],"_vs_"))[1]
  group2<-unlist(strsplit(groupVs[i,1],"_vs_"))[2]
  LFQ_1<-LFQ[,paste0("LFQ intensity ",samples[which(samples[,3] == group1),2])]
  if(!is.data.frame(LFQ_1)){
    LFQ_1 <- as.data.frame(LFQ_1)
    colnames(LFQ_1) <- paste0("LFQ intensity ",samples[which(samples[,3] == group1),2])
  }
  LFQ_2<-LFQ[,paste0("LFQ intensity ",samples[which(samples[,3] == group2),2])]
  if(!is.data.frame(LFQ_2)){
    LFQ_2 <- as.data.frame(LFQ_2)
    colnames(LFQ_2) <- paste0("LFQ intensity ",samples[which(samples[,3] == group2),2])
  }
  
  if((ncol(LFQ_1)>=3&ncol(LFQ_2)>=3)){
    quantify_flag <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE),
                               which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE))
    uniq_quantify_flag_up <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE),
                                       which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))==length(x))})==TRUE))
    uniq_quantify_flag_down <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))==length(x))})==TRUE),
                                         which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE))
    uniq_quantify_flag <- c(uniq_quantify_flag_up,uniq_quantify_flag_down)
    dif <- data.frame(new_protein[quantify_flag,1:fixlength],LFQ_1[quantify_flag,],apply(LFQ_1[quantify_flag,],1,mean,na.rm=TRUE),
                      LFQ_2[quantify_flag,],apply(LFQ_2[quantify_flag,],1,mean,na.rm=TRUE),stringsAsFactors = F,check.names = F)
    colnames(dif)[c(fixlength+ncol(LFQ_1)+1,ncol(dif))] <- c(paste0("average ",group1),paste0("average ",group2))
    dif$foldchange <- apply(LFQ_1[quantify_flag,],1,mean,na.rm=TRUE)/apply(LFQ_2[quantify_flag,],1,mean,na.rm=TRUE)
    colnames(dif)[ncol(dif)] <- paste0(group1,"/",group2)
    logFC <- log2(dif[,ncol(dif)]) 
    if(is.null(opt$sig)){
      pvalue<-c()          #用于存储p值
      for(j in 1:nrow(dif)){
        pvalue[j]<-t.test(LFQ_1[quantify_flag,][j,],LFQ_2[quantify_flag,][j,],paired=FALSE,var.equal = TRUE)$p.value
      }
      dif$"t test p value" <- pvalue
      # Volcano plot  (判断2组样品绘制VolcanoPlot)
      # ********************************************************************************************
      PValue <- (-log10(pvalue))                                                 # P值列名设置为Pvalue
      cols <- factor(ifelse(PValue > -log10(0.05)&abs(logFC) > log2(fc),ifelse( logFC> log2(fc),'up','down'),'unchange'),levels = c("unchange","down","up"))
      mycols <- c("up" = "red", "down" = "blue", "unchange" = "grey")
      levels(cols) <- c("unchange","down","up")
      xmax<-max(abs(logFC),na.rm = TRUE)
      volresult <- data.frame(logFC=logFC, pvalue=PValue, mcols=cols,name=rep("Volcano Plot",length(logFC)),stringsAsFactors = F)

      #pvalue升序排序
      increase.pvalue <- order(-volresult$pvalue)
      volresult$label <- ""
      if(colnames(dif)[3] == "Gene Name"){
        gene.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10),3]
      }else{
        gene.label <- rep(NA, length(head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10)))
      }
      pro.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10),1]
      gene.label[is.na(gene.label)|gene.label==""] <- pro.label[which(is.na(gene.label)|gene.label=="")]
      volresult$label[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10)] <- gene.label
      if(colnames(dif)[3] == "Gene Name"){
        gene.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10),3]
      }else{
        gene.label <- rep(NA, length(head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10)))
      }
      pro.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10),1]
      gene.label[is.na(gene.label)|gene.label==""] <- pro.label[which(is.na(gene.label)|gene.label=="")]
      volresult$label[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10)] <- gene.label

      p <- ggplot(data = volresult, aes(x = logFC, y = pvalue, color = cols))+geom_point(alpha=0.8, size = 1.5)+
        geom_text_repel(aes(x = logFC,y= pvalue,label=label),show.legend = FALSE)+scale_color_manual(values = mycols)+
        xlim(-xmax-1, xmax+1)+theme_bw(base_size = 18) + 
        labs(y = "-log10(p-value)", x = paste("log2(",group1,"/",group2,")",sep="")) +
        theme(axis.title = element_text(size = 12))+
        guides(colour = guide_legend(title = "Regulated Type", title.theme = element_text(size = 10), label.theme = element_text(size = 8)))+
        facet_grid(cols = vars(name), scales = "free", space = "free")
      png(filename = paste(path_vol,"Volcano_Plot_",group1,"_vs_",group2,".png",sep=""),width = 18,height = 12,units ="cm",bg="white",res=300)
      print(p)
      dev.off()
      pdf(paste(path_vol,"Volcano_Plot_",group1,"_vs_",group2,".pdf",sep=""),width = 12,height = 18)
      print(p)
      dev.off()      
    }else{
      total <- data.frame(LFQ_1[quantify_flag,],LFQ_2[quantify_flag,],stringsAsFactors = F,check.names = F)
      sig <- calc.sigAB(apply(total, 1, sum), as.data.frame(dif[,ncol(dif)]), opt$sig, difPath)
      dif$sig <- sig
      colnames(dif)[ncol(dif)] <- paste0("Significance ", opt$sig)
    }
    uniq <- data.frame(new_protein[uniq_quantify_flag,1:fixlength],LFQ_1[uniq_quantify_flag,],LFQ_2[uniq_quantify_flag,],stringsAsFactors = F,check.names = F)
    out <- extract_dif(dif, uniq, uniq_quantify_flag_up, uniq_quantify_flag_down, difpath, paste0(group1,"_vs_",group2), fixlength, wb)
    diff_display <- rbind(diff_display, out$one)
    record<-rbind(record, out$two)
    
    # 绘制丰度比(Ratio)分布图
    # ********************************************************************************************
    protein_ratio_pic(logFC = logFC,filepath = paste0(path,"/Ratio_Distribution_",group1,"_vs_",group2,".png"))

  }else{
    #需要计算significanceA或者B的导出表格，不会形成一些diff_list.txt,cluster.txt,1.txt等文件
    out <- export_dif_sigAB(LFQ_1,LFQ_2,new_protein,fixlength,group1,group2,difPath,wb,protein_ratio_pic)
    diff_display <- rbind(diff_display, out$one)
    record<-rbind(record, out$two)
  }
}

#oneway单独列出表格
file_oneway<-paste0(getwd(),"/oneway.txt")
if(file.exists(file_oneway)){
  oneway<-read.table(file_oneway,header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)  #读取需要生信分析的oneway差异组数
  for (i in 1:nrow(oneway)) {
    difPath<-paste(getwd(),"/",gsub("\\|","_",oneway[i,1],perl = TRUE),"_oneway","/",sep="")
    if(!dir.exists(difPath))
      dir.create(difPath)
    LFQ_v <- c(1:nrow(new_protein))
    LFQ_G <- c(1:nrow(new_protein))
    pan_num <- c(1:nrow(new_protein))
    tmp<-c(1:nrow(new_protein)) #筛选大于一半通道有值的
    g <- unlist(strsplit(oneway[i,1],"\\|",perl = TRUE))
    for (j in 1:length(g)) {
      LFQ_t<-LFQ[,paste0("LFQ intensity ",samples[which(samples[,3] == g[j]),2])]
      quant_num <- apply(LFQ_t, 1, function(x){return(sum(!is.na(x)))})
      pan_num <- data.frame(pan_num,quant_num,stringsAsFactors = F,check.names = F)
      tmp <- data.frame(tmp,apply(LFQ_t, 1, function(x){return(sum(!is.na(x))>(length(x)/2))}))
      LFQ_v <- data.frame(LFQ_v,LFQ_t,stringsAsFactors = F,check.names = F)
      LFQ_t[!is.na(LFQ_t)] <- g[j]
      LFQ_G <- data.frame(LFQ_G,LFQ_t,stringsAsFactors = F,check.names = F)
    }
    LFQ_v <- LFQ_v[,-1]
    LFQ_G <- LFQ_G[,-1]
    LFQ_G[LFQ_G == "NaN"] <- NA 
    pan_num <- pan_num[,-1]
    tmp <- tmp[,-1]
    pvalue<-c()
    post_hoc<-c()
    for (j in 1:nrow(new_protein)) {
      if(sum(pan_num[j,]>=2)>=2){
        lamp<-data.frame(x=na.omit(as.numeric(LFQ_v[j,])),A=factor(na.omit(as.character(LFQ_G[j,]))),stringsAsFactors = F,check.names = F)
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
    dif <- data.frame(new_protein[,c(1:fixlength)],LFQ_v,"ANOVA p value"=pvalue,"post-hoc"=post_hoc,stringsAsFactors = F,check.names = F)
    quant_pep <- intersect(which(apply(tmp, 1, function(x){sum(x==TRUE)}) == ncol(tmp)),which(pvalue<0.05))
    write.table(dif[quant_pep,1],paste0(difPath,"/diff_list.txt"),row.names=F,col.names=F,quote=F)
    record<-rbind(record,c(paste0(gsub("\\|","_",oneway[i,1],perl = TRUE),"_oneway"),"-","-",paste0(length(quant_pep),"(",round(length(quant_pep)/nrow(new_protein),3)*100,")"),"-","-"))
    cluster_path <- createdir(paste0(difPath,"/CLUSTER/"))
    write.table(dif[quant_pep,c(1,(fixlength+1):(ncol(dif)-2))],file=paste0(cluster_path,"/1.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    cluster <- dif[quant_pep,(fixlength+1):(ncol(dif)-2)]
    cluster <- matrix(as.matrix(cluster),nrow=nrow(cluster),dimnames=list(dif[quant_pep,1],colnames(cluster))) 
    cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
    cluster <- data.frame(ID=dif[quant_pep,1],cluster,stringsAsFactors = F,check.names = F)
    colnames(cluster) <- c("ID",sub("LFQ intensity ","",colnames(cluster)[-1]))
    write.table(cluster,file=paste0(cluster_path,"cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    
    annot<-dif[quant_pep,c(1,ncol(dif)-1,ncol(dif))]
    write.table(annot,paste(difPath,"/1.txt",sep=""),sep='\t',row.names=F,col.names=T,quote=F)
    
    sheet_width <- c(rep(12, fixlength), rep(15, ncol(dif) - fixlength))
    sheetname<-gsub("\\|","_",as.character(oneway[i,1]),perl = TRUE)
    sheetname <- ifelse(nchar(sheetname)>31,substr(sheetname,1,31),sheetname)
    creatsheets(wb,sheetname,sheet_width,nrow(dif),ncol(dif))
    addStyle(wb,sheetname,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#4682B4"), rows = 1, cols = grep("LFQ intensity ", colnames(dif)), gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#528B8B"), rows = 1, cols = (ncol(dif)-1):ncol(dif), gridExpand = TRUE,stack=TRUE)
    addStyle(wb, sheetname, createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(dif), gridExpand = TRUE,stack=TRUE)
    writeData(wb,sheet=sheetname,dif,colNames=TRUE,rowNames=FALSE)
  }
}
saveWorkbook(wb,paste(path_excel,"/附件3_蛋白质定量和差异分析列表.xlsx",sep = ""),overwrite =TRUE)

#添加统计学参数
record <- rbind(record,c("",NA,NA,NA,NA,NA))
record <- rbind(record,c("统计学参数",NA,NA,NA,NA,NA))
record <- rbind(record,c("差异倍数",fc,NA,NA,NA,NA))
record <- rbind(record,c("P值","<0.05",NA,NA,NA,NA))
if(is.null(opt$sig)){
  record <- rbind(record,c("统计学方法","t test",NA,NA,NA,NA))
}else{
  record <- rbind(record,c("统计学方法",paste0("Significance ", opt$sig),NA,NA,NA,NA))
}

wb <- createWorkbook()
addWorksheet(wb, sheet = "样品间相关系数",gridLines = TRUE)
addWorksheet(wb, sheet = "差异统计",gridLines = TRUE)
writeData(wb,sheet = "样品间相关系数",corsamples,colNames=TRUE,rowNames=TRUE)
writeData(wb,sheet = "差异统计",record,colNames=FALSE,rowNames=FALSE)
saveWorkbook(wb,"原始记录.xlsx",overwrite =TRUE)
write.csv(corsamples,file = "样品间相关系数.csv",row.names=TRUE,quote = FALSE)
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
  pdf(paste0(path,"/dif_display.pdf"),width = 5.5,height = 4)
  print(gp)
  dev.off()
}

