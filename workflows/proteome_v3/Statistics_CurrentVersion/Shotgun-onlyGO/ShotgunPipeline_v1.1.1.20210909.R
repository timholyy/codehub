# 载入程序包
library(actuar)
library(TeachingDemos) 
library(VennDiagram)
#windowsFonts( RMN=windowsFont("Times New Roman"))
library(openxlsx)
library(dplyr)
library(stringr)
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
# path <- "/database/qzhou/P20220301197/"
setwd(path)
fc <- ifelse(is.null(opt$fc), 2, opt$fc)
database <- ifelse(is.null(opt$database), "uniprot", opt$database)
median_val <- ifelse(is.null(opt$check), FALSE, TRUE)

args <- commandArgs()
script.path <- gsub("(--file=)|(ShotgunPipeline_v1.1.1.20210909\\.R)","",args[4])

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
path_list <- createdir(paste0(getwd(),"/All/"))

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

#提取样品的强度值
LFQ<-c(1:nrow(protein))   #将标记名变为变量名
LFQnames<-c("LFQ")        #3变量名
for (i in 1:nrow(samples)) {
  LFQ<-data.frame(LFQ,protein[,grep(paste('^',"LFQ intensity ",samples[i,1],'$',sep=""),colnames(protein),fixed=F)],stringsAsFactors=FALSE,check.names=F)
  LFQnames[i+1]<-paste("Intensity ",samples[i,2],sep = "")
}
colnames(LFQ)<-LFQnames
LFQ<-subset(LFQ,select = -LFQ)
LFQ[LFQ==0] <- NA

#提取ibaq
if(length(grep("iBAQ ",colnames(protein)))>0){
  ibaq<-c(1:nrow(protein))   #将标记名变为变量名
  ibaqnames<-c("iBAQ")        #3变量名
  for (i in 1:nrow(samples)) {
    ibaq<-data.frame(ibaq,protein[,grep(paste('^',"iBAQ ",samples[i,1],'$',sep=""),colnames(protein),fixed=F)],stringsAsFactors=FALSE,check.names=F)
    ibaqnames[i+1]<-paste("iBAQ ",samples[i,2],sep = "")
  }
  colnames(ibaq)<-ibaqnames
  ibaq<-subset(ibaq,select = -iBAQ)
  #LFQ <- as.data.frame(LFQ[,-1])
  ibaq[ibaq==0] <- NA
}


#unique peptides提取
razoruniq <- data.frame(protein[, colnames(protein) %in% paste("Razor + unique peptides ",samples[,1],sep = "")])
colnames(razoruniq)<- paste("Razor + unique peptides ",samples[,2],sep = "")
uniq <- data.frame(protein[, colnames(protein) %in% paste("Unique peptides ",samples[,1],sep = "")])
colnames(uniq)<- paste("Unique peptides ",samples[,2],sep = "")
pep <- data.frame(protein[, colnames(protein) %in% paste("Peptides ",samples[,1],sep = "")])
colnames(pep)<- paste("Peptides ",samples[,2],sep = "")
#污染蛋白指标
Reverse <- protein$Reverse %>% na2null
Contaminant <-  protein[,grep("contaminant",colnames(protein),fixed=FALSE,ignore.case = TRUE)] %>% na2null

#合并表格数据
if(length(grep("iBAQ ",colnames(protein)))>0){
new_protein <- data.frame(Contaminant=Contaminant,Reverse=Reverse,ProteinGroup=protein$"Protein IDs",FastaHeaders=protein[,grep("Fasta",colnames(protein),fixed=FALSE)],
                          Proteins=protein[,grep("(P|p)roteins",colnames(protein),fixed=FALSE)],Peptides = protein$Peptides,pep,
                          RazorUniquePeptides = protein$'Razor + unique peptides',razoruniq, UniquePeptides = protein$'Unique peptides',uniq, Coverage = protein$'Sequence coverage [%]',
                          MolWeight = protein[,grep("weight",colnames(protein),fixed=FALSE)],ibaq,LFQ,stringsAsFactors = F,check.names = F)
}else{
  new_protein <- data.frame(Contaminant=Contaminant,Reverse=Reverse,ProteinGroup=protein$"Protein IDs",FastaHeaders=protein[,grep("Fasta",colnames(protein),fixed=FALSE)],
                            Proteins=protein[,grep("(P|p)roteins",colnames(protein),fixed=FALSE)],Peptides = protein$Peptides,pep,
                            RazorUniquePeptides = protein$'Razor + unique peptides',razoruniq, UniquePeptides = protein$'Unique peptides',uniq, Coverage = protein$'Sequence coverage [%]',
                            MolWeight = protein[,grep("weight",colnames(protein),fixed=FALSE)],LFQ,stringsAsFactors = F,check.names = F)
  
}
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
LFQ <- data.frame(new_protein[,c(grep("Intensity",colnames(new_protein),fixed=FALSE))])
colnames(LFQ)<- paste("Intensity ",samples[,2],sep = "")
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
  LFQ_g <- LFQ[,paste0("Intensity ",samples[which(samples[,3] == group[i]),2])]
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

file.copy(paste0(getwd(), "/all_list.txt"),path_list)
file.rename(paste0(path_list, "/all_list.txt"), paste0(path_list, "/diff_list.txt"))
#mfuzz
# a <- samples
# a$V3 <- factor(a$V3, levels = unique(a$V3))
# mfuzz.data <- c(1:nrow(new_protein))
# if(length(levels(a$V3)) >= 3){
#   for (g in levels(a$V3)) {
#     mfuzz.data <- data.frame(mfuzz.data, apply(LFQ[,paste0("LFQ intensity ",a[which(a[,3] == g),2])], 1, mean, na.rm = TRUE))
#   }
#   mfuzz.data <- mfuzz.data[,-1]
#   colnames(mfuzz.data) <- levels(a$V3)
#   rownames(mfuzz.data) <- new_protein[,1]
#   mfuzz.data <- as.matrix(mfuzz.data)
#   mfuzz.data <- new("ExpressionSet",exprs = mfuzz.data)
#   mfuzz.r <- filter.NA(mfuzz.data, thres=0.5)
#   mfuzz.f <-  fill.NA(mfuzz.r,mode="mean")
#   tmp <- filter.std(mfuzz.f,min.std=0)
#   mfuzz.s <- standardise(tmp)
#   m <- mestimate(mfuzz.s)
#   cl <- mfuzz(mfuzz.s,c=9,m=1.25)
#   
#   wb <- createWorkbook()
#   mfuzz.cluster <- data.frame(a = rownames(mfuzz.data), stringsAsFactors = FALSE)
#   for (i in 1:9) {
#     cluster.num <- names(cl$cluster[cl$cluster == i])
#     mfuzz.cluster <- data.frame(mfuzz.cluster, cluster = c(cluster.num, rep(NA, nrow(mfuzz.cluster) - length(cluster.num))), stringsAsFactors = FALSE, 
#                                 check.names = FALSE)
#     colnames(mfuzz.cluster)[i+1] <- paste0("Cluster ", as.character(i))
#   }
#   mfuzz.cluster <- mfuzz.cluster[,-1]
#   creatsheets(wb,"Cluster",15,nrow(mfuzz.cluster),ncol(mfuzz.cluster))
#   writeData(wb,sheet="Cluster",mfuzz.cluster,colNames=TRUE,rowNames=FALSE)
#   saveWorkbook(wb,paste0(path,'Mfuzz.cluster.xlsx'),overwrite =TRUE)
#   
#   png(filename = paste0(path,'mfuzz.png'),width = 20,height = 20, units = "cm", res = 300)
#   mfuzz.plot2(mfuzz.s,cl=cl,mfrow=c(3,3),time.labels=levels(a$V3),xlab="",x11=FALSE)
#   dev.off()
#   pdf(file = paste0(path,'mfuzz.pdf'),width = 10,height = 10)
#   mfuzz.plot2(mfuzz.s,cl=cl,mfrow=c(3,3),time.labels=levels(a$V3),xlab="",x11=FALSE)
#   dev.off()
#   png(filename = paste0(path,'dmin.png'),width = 20,height = 20, units = "cm", res = 300)
#   Dmin(mfuzz.s,1.25,crange=seq(4,40,4),repeats=3,visu=TRUE)
#   dev.off()
#   pdf(file = paste0(path,'dmin.pdf'),width = 10,height = 10)
#   Dmin(mfuzz.s,1.25,crange=seq(4,40,4),repeats=3,visu=TRUE)
#   dev.off()
# }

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
pep_intensity <- pep_intensity[,-1]
experiment <- data.frame(peptide[, colnames(peptide) %in% paste("Experiment ",samples[,1],sep = "")])
colnames(experiment)<- paste("Experiment ",samples[,2],sep = "")
#加入protein name和gene name
if(database != "n"){
  progene <- new_protein[, 1:3]
  peptide$Protein <- as.character(str_extract_all(peptide$Proteins, "(?<=\\|).*?(?=\\|)"))
  peptide <- left_join(peptide ,progene, by = c("Protein" = "Protein"))
  new_pep <- data.frame(contaminant=pep_contaminant,reverse=pep_reverse,Sequence=peptide$"Sequence", Length=peptide$"Length", 
                        "Missed cleavages"=pep_misscleavages<-peptide$"Missed cleavages",Mass=peptide$"Mass", Proteins=peptide$"Proteins", 
                        "Protein Name" = peptide$`Protein Name`, "Gene Name" = peptide$`Gene Name`,
                        "Leading razor protein"=peptide$"Leading razor protein","Unique (Groups)"=peptide$"Unique (Groups)",
                        Charges=peptide$"Charges",PEP=peptide$"PEP",Score=peptide$"Score",experiment,pep_intensity,stringsAsFactors=FALSE,check.names=F)
}else{
  new_pep <- data.frame(contaminant=pep_contaminant,reverse=pep_reverse,Sequence=peptide$"Sequence", Length=peptide$"Length", 
                        "Missed cleavages"=pep_misscleavages<-peptide$"Missed cleavages",Mass=peptide$"Mass", Proteins=peptide$"Proteins", 
                       # "Protein Name" = peptide$`Protein Name`, "Gene Name" = peptide$`Gene Name`,
                        "Leading razor protein"=peptide$"Leading razor protein","Unique (Groups)"=peptide$"Unique (Groups)",
                        Charges=peptide$"Charges",PEP=peptide$"PEP",Score=peptide$"Score",experiment,pep_intensity,stringsAsFactors=FALSE,check.names=F)
}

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
setwidths <- c(rep(8.83,7),13,rep(8.83,4),rep(12.75,ncol(new_pep)-12))
creatsheets(wb,"peptides",setwidths,nrow(new_pep),ncol(new_pep))
addStyle(wb,"peptides",createStyle(fgFill = "#575757"), rows = 1, cols = 1:(ncol(new_pep)-nrow(samples)), gridExpand = TRUE,stack=TRUE)
addStyle(wb,"peptides",createStyle(fgFill = "#4682B4"), rows = 1, cols = (ncol(new_pep)-nrow(samples)+1):ncol(new_pep), gridExpand = TRUE,stack=TRUE)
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
#输出统计文件
write.table(data.frame(Spectrum=c(spetrum.total, spetrum.identity),peptide=c(nrow(new_pep), sum(new_pep$"Unique (Groups)" == "yes")),
                       protein=c(nrow(new_protein), sum(new_protein$"Identified or Quantified" == "Quantified")),
                       stringsAsFactors = F),file = paste0(path,"Statistic.csv"),sep = ',',col.names = T,row.names = F,quote = F)

#venn图绘制（组内的是每个样品中有值的就认为有值，组内是2-5个重复才画venn，组间是每个样品组中至少一个通道有值就认为该蛋白在该样品组中鉴定到的，作图也是2-5组）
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
annot <-paste("Median Score = ",Median,"\n","Percentage =",QC,"% (Score>60)",sep="")
write.table(annot,paste0(path,"PeptideScore.txt"),row.names=FALSE,col.names=FALSE,sep=",")

# Mass Error Distribution
# ********************************************************************************************************************
evidence<-read.table("evidence.txt",header=T,sep="\t",fill=TRUE,quote = "",encoding='UTF-8',check.names=F)                      # 肽段鉴定表
mass_error <- data.frame(MassError=evidence$`Mass error [ppm]`,Score=evidence$Score,type=rep("Mass Error Distribution",nrow(evidence)),stringsAsFactors = F)
mass_error <- na.omit(mass_error)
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

record <- data.frame("Peptides" = 0,	"Unique peptides"	= 0, "Protein Groups" = 0, "Identified" = 0, check.names = FALSE)

for(i in 1:nrow(samples)){
  Pep <- length(which(!is.na(new_pep[,paste0("Experiment ",samples$V2[i])])))
  Unique<- length(which(!is.na(new_pep[new_pep$`Unique (Groups)` == "yes",paste0("Experiment ",samples$V2[i])])))
  PG <- length(which(new_protein[,paste0("Peptides ",samples$V2[i])]>0))
  Iden <- length(which(new_protein[,paste0("Unique peptides ",samples$V2[i])]>0))
  record[i,] <- c(Pep,Unique,PG,Iden)
  rownames(record)[i] <- samples$V2[i]
}
record[(nrow(samples)+1),] <- c(nrow(new_pep), nrow(new_pep[new_pep$`Unique (Groups)` == "yes",]),
                                nrow(new_protein),length(which(new_protein$UniquePeptides>0)))
rownames(record)[(nrow(samples)+1)] <- "Total"
write.table(record,"原始记录.xls",row.names=TRUE,col.names=FALSE,sep="\t")
