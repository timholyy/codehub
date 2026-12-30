# 载入程序包
library(actuar)
library(TeachingDemos) 
library(VennDiagram)
library(openxlsx)
library(dplyr)
library(plyr)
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
library(FactoMineR)
library(car)
library(WGCNA)
library(getopt)
library(plotrix)
library(lemon)
library(impute)
library(myplot)
library(Mfuzz)
library(stringr)
library(plotly)
library(htmlwidgets)
library(ggpubr)
library(ggrepel)
library(igraph)

spec <- matrix(
  c("input.path",  "i", 1, "character", "路径,必填",
    "fc", "f", 2, "double",  "差异倍数（不填默认是2）",
    "wgcna",  "w", 2, "character",  "要做WGCNA填写w",
    "database", "d", 2, "character", "数据库（不填默认是uniprot，填e代表emsenmble数据库，填n代表自建库），如果是uniprot不填就好了",
    "help",   "h", 0, "logical",  "This is Help!"),
  byrow=TRUE, ncol=5)
opt <- getopt(spec=spec)
if ( !is.null(opt$help) || is.null(opt$input.path)) {
  cat(getopt(spec, usage=TRUE))
  q(status=1)
}
path <- opt$input.path
#path <- "C:\\Users\\wwu.APTDC\\Desktop\\test\\DIA\\2"
setwd(path)
fc <- ifelse(is.null(opt$fc), 1.5, opt$fc)
database <- ifelse(is.null(opt$database), "uniprot", opt$database)
w <- ifelse(is.null(opt$wgcna), FALSE, TRUE)


#需要创建的文件夹，并返回变量
createdir <- function(x){
  if(!dir.exists(x))
    dir.create(x)
  return(x)
}

path.evaluation <- createdir(str_c(path, '/Evaluation'))
system("rm sample_protein_group.xls")

#读入蛋白及肽段文件
xfile <- dir(pattern = "xls")
pro <- xfile[grep("protein",xfile,fixed = F)]
if(length(pro)==0 || pro[1] == "sample_protein_group.xls"){
  pro <- xfile[grep("Protein",xfile,fixed = F)]
}
pep <- xfile[grep("peptide",xfile,fixed = F)]
if(length(pep)==0){
  pep <- xfile[grep("Peptide",xfile,fixed = F)]
}

#需要的一些函数和全局参数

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

#需要创建的文件夹，并返回变量
createdir <- function(x){
  if(!dir.exists(x))
    dir.create(x)
  return(x)
}

path_excel <- createdir(paste0(getwd(), '/质谱鉴定和定量结果'))

#读取标记名对应的样品名
samples<-read.table('samples.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)
if(ncol(samples) != 3){
  print("samples.txt need three columns!")  #如果不是三列，就会停止
  stop()
}
rownames(samples) <- samples[,2]

#生成附件2_肽段分析列表
peptides<-read.table(pep,fill=FALSE,header=T,sep="\t",quote = "",check.names=F,comment.char = "$", stringsAsFactors = FALSE)

#提取肽段，修饰位点信息，电荷数，漏切位点数目
result <- data.frame(Sequence = "Sequence", Modifications = "Modifications", Charge = "Charge", 
                     "Missed Cleavages" ="Missed Cleavages", stringsAsFactors = FALSE)
extractM <- function(x){
  mod <- ""
  while (TRUE) {
    Fnum <- regexpr("\\[.+?\\]",x,perl = TRUE)
    if(Fnum==-1)
      break()
    if(Fnum==1){
      a <- substr(x,Fnum,Fnum+attr(Fnum,"match.length")-1)
      b <- sub("\\[","",a,perl = TRUE)
      mod <- paste0(mod,sub("\\]","",b,perl = TRUE),";")
      x <- sub(a,"",x,fixed = TRUE)
    }else{
      a <- substr(x,Fnum,Fnum+attr(Fnum,"match.length")-1)
      mod <- paste0(mod,substr(x,Fnum-1,Fnum-1),as.character(Fnum-1),"(",substr(a,2,nchar(a)-5),");")
      x <- sub(a,"",x,fixed = TRUE)
    }
  }
  if(mod != "")
    mod <- substr(mod,1,nchar(mod)-1)
  result <- c(mod,x)
  return(result)
}
extractMC <- function(x){
  num <- 0
  result <- toupper(x)
  for (i in 1:(nchar(result)-1)) {
    a <- substr(result,i,i)
    if(a=="K"|a=="R"){
      if(substr(result,i+1,i+1)!="P"){
        num <- num + 1
      }
    }
  }
  return(num) 
}
for (i in 1:nrow(peptides)) {
  pnum <- regexpr("\\d+$",peptides$EG.PrecursorId[i],perl = TRUE)
  charge <- substr(peptides$EG.PrecursorId[i],pnum,(pnum+attr(pnum,"match.length")))
  seq <- sub("_\\.\\d+$","",sub("^_","",peptides$EG.PrecursorId[i],perl = TRUE))
  seqresult <- extractM(seq)
  result[i,] <- c(seqresult[2], seqresult[1], charge, extractMC(seqresult[2]))
}

#获取肽段强度值
pepLFQ <- c(1:nrow(peptides))
pepLFQnames<-c("LFQ")
for (i in 1:nrow(samples)) {
  kk <- paste0(sub("\\.PG\\.Quantity","",samples[i,1],perl=TRUE),".EG.TotalQuantity (Settings)")
  Q <- peptides[,grep(kk,colnames(peptides),fixed=TRUE)]
  pepLFQ <- data.frame(pepLFQ,Q,stringsAsFactors=FALSE,check.names=F)
  pepLFQnames[i+1] <- as.character(samples[i,2])
}
colnames(pepLFQ) <- pepLFQnames
pepLFQ <- subset(pepLFQ, select = -LFQ)
pepLFQ[pepLFQ == 'Filtered'] <- NA
pepLFQ[pepLFQ == 'NaN'] <- NA
pepLFQ <- data.frame(lapply(pepLFQ, as.numeric),stringsAsFactors=FALSE,check.names=F)

#形成肽段data.frame
new_peptide <- data.frame(result, PEP.IsProteinGroupSpecific = peptides$PEP.IsProteinGroupSpecific,
                          PEP.IsProteotypic = peptides$PEP.IsProteotypic,  PG.Cscore = peptides$PG.Cscore,
                          PG.ProteinAccessions = peptides$PG.ProteinAccessions, PG.ProteinDescriptions = peptides$PG.ProteinDescriptions,
                          PG.ProteinGroups = peptides$PG.ProteinGroups, PG.ProteinNames = peptides$PG.ProteinNames,PG.Genes = peptides$PG.Genes,
                          pepLFQ,stringsAsFactors=FALSE, check.names=FALSE)
if (database == "n"){
  new_peptide <- data.frame(result, PEP.IsProteinGroupSpecific = peptides$PEP.IsProteinGroupSpecific,
                            PEP.IsProteotypic = peptides$PEP.IsProteotypic,  PG.Cscore = peptides$PG.Cscore,
                            PG.ProteinAccessions = peptides$PG.ProteinAccessions,
                            PG.ProteinGroups = peptides$PG.ProteinGroups,
                            pepLFQ,stringsAsFactors=FALSE, check.names=FALSE)
  #字符太大无法写入excel单元格的处理,截取32000个字符写入单元格，如果有太长会输出txt文件
  longstr <- FALSE
  new_peptide_longstr <- new_peptide
  for(i in 1:nrow(new_peptide)){
    for(j in 8:11){
      if(!is.na(new_peptide[i,j])){
        if(nchar(new_peptide[i,j])>32000){
          new_peptide[i,j]<-substr(new_peptide[i,j],1,32000)
          longstr<-TRUE
        }
      }
    }
  }
  if(longstr){
    write.table(new_peptide_longstr,"附件2_肽段鉴定列表.txt",row.names=FALSE,col.names=TRUE,sep="\t")
  }
  
  wb <- createWorkbook() # 创建excel工作簿
  setwidths <- c(rep(12.43, 12), rep(12.75, ncol(new_peptide) - 12))
  creatsheets(wb,"sheet1",setwidths,nrow(new_peptide),ncol(new_peptide))
  addStyle(wb,"sheet1",createStyle(fgFill = "#575757"), rows = 1, cols = 1:9, gridExpand = TRUE,stack=TRUE)
  addStyle(wb,"sheet1",createStyle(fgFill = "#4682B4"), rows = 1, cols = 10:ncol(new_peptide), gridExpand = TRUE,stack=TRUE)
  addStyle(wb, "sheet1", createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(new_peptide), gridExpand = TRUE,stack=TRUE)
  writeData(wb,sheet="sheet1",new_peptide,colNames=TRUE,rowNames=FALSE)
  saveWorkbook(wb,paste(path_excel,"/附件2_肽段鉴定列表.xlsx",sep=""),overwrite =TRUE)
}
#字符太大无法写入excel单元格的处理,截取32000个字符写入单元格，如果有太长会输出txt文件
longstr <- FALSE
new_peptide_longstr <- new_peptide
for(i in 1:nrow(new_peptide)){
  for(j in 8:11){
    if(!is.na(new_peptide[i,j])){
      if(nchar(new_peptide[i,j])>32000){
        new_peptide[i,j]<-substr(new_peptide[i,j],1,32000)
        longstr<-TRUE
      }
    }
  }
}
if(longstr){
  write.table(new_peptide_longstr,"附件2_肽段鉴定列表.txt",row.names=FALSE,col.names=TRUE,sep="\t")
}

wb <- createWorkbook() # 创建excel工作簿
setwidths <- c(rep(12.43, 12), rep(12.75, ncol(new_peptide) - 12))
creatsheets(wb,"sheet1",setwidths,nrow(new_peptide),ncol(new_peptide))
addStyle(wb,"sheet1",createStyle(fgFill = "#575757"), rows = 1, cols = 1:12, gridExpand = TRUE,stack=TRUE)
addStyle(wb,"sheet1",createStyle(fgFill = "#4682B4"), rows = 1, cols = 13:ncol(new_peptide), gridExpand = TRUE,stack=TRUE)
addStyle(wb, "sheet1", createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(new_peptide), gridExpand = TRUE,stack=TRUE)
writeData(wb,sheet="sheet1",new_peptide,colNames=TRUE,rowNames=FALSE)
saveWorkbook(wb,paste(path_excel,"/附件2_肽段鉴定列表.xlsx",sep=""),overwrite =TRUE)

# 生成附件1_蛋白鉴定列表
Proteins<-read.table(pro,fill=FALSE,header=T,sep="\t",encoding='UTF-8',quote = "",comment.char = "$",check.names=F,stringsAsFactors = FALSE)

#提取蛋白名
if (database == "uniprot"){
Proteinnames <- lapply(Proteins$PG.ProteinDescriptions, function(x){return(strsplit(x,";")[[1]][1])}) %>% unlist()
genenames <- lapply(Proteins$PG.Genes, function(x){return(strsplit(x,";")[[1]][1])}) %>% unlist()
}
#提取强度值
LFQ <- c(1:nrow(Proteins))   #将标记名变为变量名
LFQnames <- c("LFQ")        #3变量名
for (i in 1:nrow(samples)) {
  Q1 <- Proteins[,grep(samples[i,1],colnames(Proteins),fixed=TRUE)]
  LFQ <- data.frame(LFQ,Q1,stringsAsFactors=FALSE,check.names=F)
  LFQnames[i+1] <- as.character(samples[i,2])
}
colnames(LFQ) <- LFQnames
LFQ <- subset(LFQ,select = -LFQ)
LFQ[LFQ=='Filtered'] <- NA
LFQ[LFQ=='NaN'] <- NA
LFQ <- data.frame(lapply(LFQ, as.numeric),stringsAsFactors=FALSE,check.names=F)

#形成sample_protein_group.xls这个文件
LFQ.temp <- LFQ[,samples[which(samples[,3] != "QC"),2]]
LFQ.pep.temp <- pepLFQ[,samples[which(samples[,3] != "QC"),2]]
group.sum <- data.frame(colnames(LFQ.temp),apply(LFQ.temp, 2, function(x){
  return(sum(!is.na(x)))
}),apply(LFQ.pep.temp, 2, function(x){return(sum(!is.na(x)))}),stringsAsFactors = FALSE)
wb <- createWorkbook() # 创建excel工作簿
addWorksheet(wb, "sheet1",gridLines = TRUE)
writeData(wb,sheet="sheet1",group.sum,colNames=FALSE,rowNames=FALSE)
saveWorkbook(wb,"sample_protein_group.xls",overwrite =TRUE)


col_dict <- c("#473C8B","#EE4000","#FFA500","#00A08A","#F98400","#85D4E3","#F4B5BD","#9C964A","#CDC08C","#FAD77B",
              "#E6A0C4","#C6CDF7","#D8A499","#7294D4","#009540","#34a7e2", "#ba1723",
              "#f6b130","#94c221")
bardata <- data.frame(samples = colnames(LFQ.temp), count = unlist(apply(LFQ.temp, 2, function(x){return(sum(!is.na(x)))})),
                      type = samples[colnames(LFQ.temp),3],class = "Identified Protein Groups",stringsAsFactors = FALSE)
p1 <- ggplot(bardata, aes(x = samples, y = count, fill = type)) +
  geom_bar(stat = "identity", width = 0.6)+
  theme_bw()+
  scale_fill_manual(values = col_dict[1:length(unique(bardata$type))])+
  labs(y = "Protein Groups")+
  theme(axis.title.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.text = element_text(size = 15),
        legend.position = "none")+
  scale_y_continuous(expand = c(0,0),limits = c(0, max(bardata$count)*1.2))+
  facet_grid(cols = vars(class), scales = "free", space = "free")+
  geom_hline(yintercept = max(bardata$count)/2, linetype = 2, size = 0.8)

#形成肽段的柱状图
pepLFQ.temp <- pepLFQ[,samples[which(samples[,3] != "QC"),2]]
bardata.pep <- data.frame(samples = colnames(pepLFQ.temp), count = unlist(apply(pepLFQ.temp, 2, function(x){return(sum(!is.na(x)))})),
                          type = samples[colnames(pepLFQ.temp),3], class = "Identified Peptides",stringsAsFactors = FALSE)
p2 <- ggplot(bardata.pep, aes(x = samples, y = count, fill = type)) +
  geom_bar(stat = "identity", width = 0.6)+
  theme_bw()+
  scale_fill_manual(values = col_dict[1:length(unique(bardata.pep$type))])+
  labs(y = "Unique Peptides")+
  theme(axis.title.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.text = element_text(size = 15),
        legend.position = "none")+
  scale_y_continuous(expand = c(0,0),limits = c(0, max(bardata.pep$count)*1.2))+
  facet_grid(cols = vars(class), scales = "free", space = "free")+
  geom_hline(yintercept = max(bardata.pep$count)/2, linetype = 2, size = 0.8)
plot_row <- plot_grid(p2,p1)
legend <- get_legend(
  p1 + guides(color = guide_legend(nrow = 1)) +
    theme(legend.position = "bottom",
          legend.title = element_blank())
)

p <- plot_grid(plot_row, legend,ncol = 1,rel_heights = c(1, 0.1))
ggsave(filename = str_c(path, '/Evaluation/statistics.png'), plot = p,
       device = "png",width = 22,height = 16,units ="cm",,bg="white", dpi=300)
ggsave(str_c(path, '/Evaluation/statistics.pdf'),plot = p,device = "pdf",width = 10,height = 8)


pro_names<-c(1:nrow(Proteins))
for (i in 1:nrow(Proteins)) {
  menames <- unlist(strsplit(Proteins$PG.ProteinAccessions[i],";",fixed=TRUE))
  pro_names[i] <- ifelse(menames[1] %in% pro_names, menames[2], menames[1])
}


#蛋白对应的肽段数目
seqnum <- c()
for(i in 1:nrow(Proteins)){
  pepnum <- length(peptides[which(peptides$"PG.ProteinAccessions" == Proteins$"PG.ProteinAccessions"[i]),1])
  seqnum <- c(seqnum,pepnum)
}
if (database == "uniprot"){
new_protein <- data.frame(Protein = pro_names, "Protein Description" = Proteinnames, "Gene Name" = genenames,
                          "PG.ProteinGroups" = Proteins$PG.ProteinGroups, "PG.ProteinAccessions" = Proteins$PG.ProteinAccessions,
                          "PG.Genes" = Proteins$PG.Genes, "PG.ProteinDescriptions" = Proteins$PG.ProteinDescriptions,
                          "PG.ProteinNames" = Proteins$PG.ProteinNames, SequenceNumber = seqnum, LFQ, stringsAsFactors=FALSE, check.names=FALSE)

fixlength <- ncol(new_protein) - ncol(LFQ)
}
if (database == "e"){
  Proteinnames <- c()
  genenames<-c()
  for (i in 1:length(Proteins$PG.ProteinDescriptions)) {
    a<-as.character(Proteins$PG.ProteinDescriptions[i])
    if(grepl("description:",a,fixed = TRUE)){
      Fnum<-regexpr("description:.+",a,perl = TRUE)
      me <- substr(a,Fnum+12, Fnum+attr(Fnum,"match.length"))
      Proteinnames <- c(Proteinnames, sub(" \\[.+$","",me,perl=TRUE))
      if(grepl("gene_symbol:",a,fixed = TRUE)){
        d<-regexpr("gene_symbol:.+? description",a,perl = TRUE)
        dme <- substr(a,d+12, d+attr(d,"match.length"))
        genenames<-c(genenames,sub(" description:","",dme,perl=TRUE))
      }else{
        genenames<-c(genenames,"")
      }
    }else{
      Proteinnames <- c(Proteinnames,"")
      if(grepl("gene_symbol:",a,fixed = TRUE)){
        d<-regexpr("gene_symbol:.+? description",a,perl = TRUE)
        dme <- substr(a,d+12, d+attr(d,"match.length"))
        genenames<-c(genenames,sub(" description:","",dme,perl=TRUE))
      }else{
        genenames<-c(genenames,"")
      }
    }
  }
  new_protein <- data.frame(Protein = sub("\\.\\d+$","",pro_names), "Protein Description" = Proteinnames, "Gene Name" = genenames,
                            "PG.ProteinGroups" = Proteins$PG.ProteinGroups, "PG.ProteinAccessions" = Proteins$PG.ProteinAccessions,
                            "PG.Genes" = Proteins$PG.Genes, "PG.ProteinDescriptions" = Proteins$PG.ProteinDescriptions,
                            "PG.ProteinNames" = Proteins$PG.ProteinNames, SequenceNumber = seqnum, LFQ, stringsAsFactors=FALSE, check.names=FALSE)
  
  fixlength <- ncol(new_protein) - ncol(LFQ)
}
if (database == "n"){
  new_protein <- data.frame(Protein = pro_names, Accessions = Proteins$PG.ProteinAccessions,
                            SequenceNumber = seqnum, LFQ , stringsAsFactors=FALSE, check.names=FALSE)
  
  fixlength <- ncol(new_protein) - ncol(LFQ)
}
#将定量值之前的长度写入文本文件中，以便进行后续 概述_鉴定与定量总览.xlsx中鉴定总览的sheet的标色
write.table(fixlength,"fixlength.txt",row.names=F,col.names=F,quote=F)

#字符太大无法写入excel单元格的处理,截取32000个字符写入单元格，如果有太长会输出txt文件
longstr<-FALSE
new_protein_longstr<-new_protein
for(i in 1:nrow(new_protein)){
  for(j in 2:5){
    if(is.na(new_protein[i,j]) || new_protein[i,j] == "")
      next()
    if(nchar(new_protein[i,j])>32000){
      new_protein[i,j]<-substr(new_protein[i,j],1,32000)
      longstr<-TRUE
    }
  }
}
if(longstr){
  write.table(new_protein_longstr,"附件1_蛋白质鉴定列表.txt",row.names=FALSE,col.names=TRUE,sep="\t")
}

wb <- createWorkbook() # 创建excel工作簿
setwidths <- c(rep(12.43, fixlength), rep(12.75, ncol(new_protein) - fixlength))
creatsheets(wb,"proteinGroups",setwidths,nrow(new_protein),ncol(new_protein))
addStyle(wb,"proteinGroups",createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
addStyle(wb,"proteinGroups",createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):ncol(new_protein), gridExpand = TRUE,stack=TRUE)
addStyle(wb, "proteinGroups", createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(new_protein), gridExpand = TRUE,stack=TRUE)
writeData(wb,sheet="proteinGroups",new_protein,colNames=TRUE,rowNames=FALSE)
saveWorkbook(wb,paste(path_excel,"/附件1_蛋白质鉴定列表.xlsx",sep=""),overwrite =TRUE)

write.table(new_protein[,1],"all_list.txt",row.names=F,col.names=F,quote=F)


#mfuzz

a <- filter(samples, V3!="QC")
a$V3 <- factor(a$V3, levels = unique(a$V3))
mfuzz.data <- c(1:nrow(new_protein))
 if(length(levels(a$V3)) >= 3){
  for (g in levels(a$V3)) {
    if(nrow(a[a[,3] == g,]) > 1){
    mfuzz.data <- data.frame(mfuzz.data, apply(new_protein[,a[a$V3==g,2]], 1, mean, na.rm = TRUE))
    }else{
      mfuzz.data <- data.frame(mfuzz.data, new_protein[,a[which(a[,3] == g),2]])  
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
  saveWorkbook(wb,paste0(path,'/Evaluation/Mfuzz.cluster.xlsx'),overwrite =TRUE)
  
  png(filename = paste0(path,'/Evaluation/mfuzz.png'),width = 30,height = 30, units = "cm", res = 300)
  mfuzz.plot2(mfuzz.s,cl=cl,mfrow=c(3,3),time.labels=levels(a$V3),xlab="",x11=FALSE)
  dev.off()
  pdf(file = paste0(path,'/Evaluation/mfuzz.pdf'),width = 15,height = 15)
  mfuzz.plot2(mfuzz.s,cl=cl,mfrow=c(3,3),time.labels=levels(a$V3),xlab="",x11=FALSE)
  dev.off()
  png(filename = paste0(path,'/Evaluation/dmin.png'),width = 20,height = 20, units = "cm", res = 300)
  Dmin(mfuzz.s,1.25,crange=seq(4,40,4),repeats=3,visu=TRUE)
  dev.off()
  pdf(file = paste0(path,'/Evaluation/dmin.pdf'),width = 10,height = 10)
  Dmin(mfuzz.s,1.25,crange=seq(4,40,4),repeats=3,visu=TRUE)
  dev.off()
 }

#蛋白强度分布箱线图绘制
protein.abundance <- new_protein[,samples[,2]] %>% log2()
protein.abundance.plot <- data.frame(sample = "a", abundance=0, Group="A",stringsAsFactors = FALSE)
for (i in 1:ncol(protein.abundance)) {
  one.sample <- data.frame(sample=colnames(protein.abundance)[i], abundance=protein.abundance[,i],
                           Group=samples[which(samples[,2]==colnames(protein.abundance)[i]),3], stringsAsFactors = FALSE)
  protein.abundance.plot <- rbind(protein.abundance.plot, one.sample)
}
protein.abundance.plot <- protein.abundance.plot[-1,]
protein.abundance.plot$Group <- factor(protein.abundance.plot$Group, levels = unique(samples[,3]))
protein.abundance.plot$class <- "Protein Abundance"
p <- ggplot(data = protein.abundance.plot, aes(x = sample, y = abundance, fill = Group)) +
  geom_boxplot() +
  labs(x = "Samples", y = "log2(Protein Abundance)")+
  scale_fill_manual(values = col_dict[1:length(unique(protein.abundance.plot$Group))])+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    strip.text = element_text(size = 20),
    axis.title.x = element_text(size = 15, margin = margin(0.5,0,0,0,"cm")),
    axis.title.y = element_text(size = 15, margin = margin(0,0.5,0,0,"cm")),
    axis.text.x = element_blank(),
    plot.margin = margin(0.5,1,1,1,"cm")
  )+facet_grid(cols = vars(class), scales = "free", space = "free")

ggsave(filename = str_c(path, '/Evaluation/Abundance_boxplot.png'), plot = p,
       device = "png",width = 22,height = 16,units ="cm",bg="white", dpi=300)
ggsave(str_c(path, '/Evaluation/Abundance_boxplot.pdf'),plot = p,device = "pdf",width = 10,height = 8)


# 组间Venn绘制函数和花瓣图的函数
# ****************************************************************************************************************************************************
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
VennPipe <- function(set,path,group,venncolor){
  margin_dis <- ifelse(max(nchar(group))>12,0.1,0.05)
  if(length(group)==2){
    venn <- venn.diagram(as.list(set),category.names=group,lwd=1,lty=2,cat.cex=2,cex=2,cat.pos=0,col=venncolor[1:length(group)],fill=venncolor[1:length(group)],cat.col=venncolor[1:length(group)],reverse=TRUE,filename =NULL,margin=0.1,na="remove",scaled=F)
  }else{
    venn <- venn.diagram(as.list(set),category.names=group,lwd=1,lty=2,cat.cex=2,cex=2,col=venncolor[1:length(group)],fill=venncolor[1:length(group)],cat.col=venncolor[1:length(group)],reverse=TRUE,filename =NULL,margin=0.1,na="remove",scaled=F)
  }
  png(filename =paste0(path,"/venn.png") ,width = ifelse(length(group)>=3,25,18),height = ifelse(length(group)>=3,25,18),units ="cm",bg="white",res=300) 
  grid.draw(venn)
  dev.off()
  
  pdf(file =paste0(path,"/venn.pdf") ,width = ifelse(length(group)>=3,15,10),height = ifelse(length(group)>=3,15,10)) 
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
#获取每个样品组蛋白的交集


#每一个样品组
group <- levels(as.factor(samples[,3]))
group <- group[which(tolower(group) != "qc")]
set <- data.frame(set=new_protein[,1],stringsAsFactors = F)
for (i in 1:length(group)) {
  LFQ_g<-LFQ[,samples[which(samples[,3] == group[i]),2]]
  if(!is.data.frame(LFQ_g)){
    LFQ_g<-as.data.frame(LFQ_g)
    colnames(LFQ_g) <- samples[which(samples[,3] == group[i]),2]
  }
  flag <-which(apply(LFQ_g, 1, function(x){ifelse((length(x)-sum(is.na(x)))>length(x)/2,TRUE,FALSE)})==TRUE)
  set <- data.frame(set,c(new_protein[flag,1],rep(NA,nrow(LFQ_g)-length(flag))),stringsAsFactors = F)
  colnames(set)[ncol(set)] <- group[i]
}
set <- set[,-1]
venncolor <- c("#473C8B","#EE4000","#FFA500","#458B00","#9A32CD")
if(length(group)<=5&length(group)>=2){
  VennPath_out <- paste0(path,"/Venn")
  dir.create(VennPath_out)
  VennPipe(set=set,path = VennPath_out,group = group,venncolor=venncolor)
}else if(length(group)>5){
  VennPath_out <- paste0(path,"/Venn")
  dir.create(VennPath_out)
  labels <- c()
  nums <- c()
  get.common <- c()
  for (i in 1:ncol(set)) {
    labels <- c(labels, colnames(set)[i])
    nums <- c(nums, length(setdiff(as.vector(na.omit(set[,i])),unique(unlist(apply(set[,-i], 2, function(x){return(na.omit(x))}))))))
    if(i == 1){
      get.common <- as.vector(na.omit(set[,i]))
    }else{
      get.common <- intersect(get.common, as.vector(na.omit(set[,i])))
    }
  }
  png(filename =paste0(VennPath_out,"/venn.png") ,width = 15,height = 15,units ="cm",bg="white",res=300) 
  flower_plot(labels, nums, length(get.common), 90, 0.5, 2,ellipse_col=col_dict[1:ncol(set)])
  dev.off()
  pdf(file =paste0(VennPath_out,"/venn.pdf") ,width = 10,height = 10) 
  flower_plot(labels, nums, length(get.common), 90,0.5, 2,ellipse_col=col_dict[1:ncol(set)])
  dev.off()
}
log<-list.files(getwd(),pattern="log")
file.remove(log)


temp.qc <- new_protein[,c(1, (fixlength + 1):ncol(new_protein))]
rownames(temp.qc) <- new_protein[,1]
if(w){
  #创建WGCNA的文件夹
  wgcna_path <- createdir(paste0(getwd(), '/WGCNA'))
  expr <- temp.qc[,-grep("(^QC-\\d+$)|(^QC\\d+$)",colnames(temp.qc))]
  write.table(expr, paste0(wgcna_path, '/expression.txt'), sep = '\t', row.names = FALSE, col.names = TRUE, quote = FALSE, na = "")
  rownames(expr) <- expr[, 1]
  expr <- expr[, -1]
  trait_form <- 0
  if(file.exists('trait.txt')){
    file.copy('trait.txt', paste0(getwd(), '/WGCNA/trait.txt'))
    trait_form <- 1
  }else{
    datTraits <- samples[-grep("^QC$", samples[,3]), 2:3]
    names(datTraits) <- c("sample", "group")
    write.table(datTraits, paste0(wgcna_path, '/trait.txt'), sep = '\t', row.names = FALSE, col.names = TRUE, quote = FALSE, na = "")
  }
  enableWGCNAThreads(nThreads = 3)
  type <- "unsigned"
  # Setting model cutoff of R2, default：0.9
  cex1 <- 0.9
  #=======================================================================#
  #判断是否有值(每组有三个值)
  #判断是否大于一半有值
  expr <- expr[apply(expr, 1, function(x){return(sum(!is.na(x))>length(x)/2)}),]
  
  #判断是否有组别是全空的
  pan <- function(x){
    rmnum <- apply(x, 1, function(da){return(sum(!is.na(da))<length(da)/2)})
    return(which(rmnum == TRUE))
  }
  #判断每组是不是都是空的
  rnum <- c()
  for(sam in levels(as.factor(samples[colnames(expr),3]))){
    samq <- expr[, filter(samples, V3 %in% sam)[,2]]  #样品定量值
    k <- pan(samq)
    rnum <- union(rnum, k)
  }
  print(rnum)
  if(length(rnum) != 0)
    expr <- expr[-rnum,]
  expr <- log2(expr)
  res_expr <- data.frame(proteinid = rownames(expr), expr)
  write.table(res_expr, file = paste0(wgcna_path, "/Protein.Expr.xls"), sep = "\t", col.names = T, row.names = F, quote = F)
  
  expr <- as.data.frame(t(expr))
  res_filtered_expr <- data.frame(proteinid = colnames(expr), t(expr))
  write.table(res_filtered_expr, file = paste0(wgcna_path, "/Protein.Filtered.Expr.xls"), sep = "\t", 
              col.names = T, row.names = F, quote = F)
  if (trait_form){
    # 如有性状数据，则读入性状数据(行：样本名，列：性状名，数目要于表达谱数据一致，名字也要一致)
    datTraits <- read.table(file = "trait.txt", sep = "\t", header = T, stringsAsFactors = F, row.names = 1, comment.char = "*")
    Traits <- datTraits
  }else{
    # 如没有性状数据，则使用样本分组数据，读入样本分组数据（第一列：样本名，第二列：组名）  
    group_list <- factor(datTraits$group, levels = unique(datTraits$group))
    Traits <- model.matrix(~group_list+0)
    Traits <- as.data.frame(Traits)
    colnames(Traits) <- levels(group_list)
    rownames(Traits) <- datTraits$sample
  }
  
  match_traits <- match(row.names(expr), row.names(Traits))
  Traits <- Traits[match_traits,]
  res_trait <- data.frame(sampleid = rownames(Traits), Traits)
  write.table(res_trait, file = paste0(wgcna_path, "/trait.xls"), sep = "\t", col.names = T, row.names = F, quote = F)
  Module.path <- createdir(paste0(wgcna_path, "/Module"))
  setwd(Module.path)
  # Next we cluster the samples (in contrast to clustering genes that will come later) to see if there are any obvious outliers
  sampleTree <- hclust(dist(expr), method = "average")
  png(filename = "Sample_cluster.png", width = 40, height = 35, units = "cm", res = 300)   #原width = 20 height = 15
  par(mar = c(2,5,5,2))
  plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex = 0.9, cex.lab = 1.5,
       cex.axis = 1.2, cex.main = 1.2)
  dev.off()
  
  # Choosing the soft-thresholding power: analysis of network topology
  powers <- c(c(1:10), seq(from = 12, to=20, by=2))
  sft <- pickSoftThreshold(expr, powerVector = powers, networkType = type, verbose = 5)
  sft$powerEstimate
  
  png(filename = "Scale_Free_Topology_Model_Fit.png", width = 22, height = 15, units = "cm", res = 300)
  par(mfrow = c(1,2))
  plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
       xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
       main = paste("Scale independence"))
  text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
       labels=powers,cex=cex1,col="red")
  abline(h=0.90,col="red")
  plot(sft$fitIndices[,1], sft$fitIndices[,5],
       xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
       main = paste("Mean connectivity"))
  text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
  dev.off()
  # Choosing the WGCNA default soft-thresholding power
  power <- sft$powerEstimate
  if(is.na(power)){
    power <- sft$fitIndices[which((-sign(sft$fitIndices[,3])*sft$fitIndices[,2]) == max(-sign(sft$fitIndices[,3])*sft$fitIndices[,2])),1]
  }
  #power <- 18
  
  #=======================================================================#
  
  # One-step network construction and module detection
  net <- blockwiseModules(expr, power = power, maxBlockSize = 7000,
                          networkType = type, minModuleSize = 30,
                          reassignThreshold = 0, mergeCutHeight = 0.25,
                          numericLabels = TRUE, pamRespectsDendro = FALSE,
                          saveTOMs = TRUE, replaceMissingAdjacencies = TRUE,
                          saveTOMFileBase = "WGCNATOM",
                          verbose = 3)
  
  table(net$colors)
  
  mergedColors <- labels2colors(net$colors)
  
  png(filename = "PlotModule.png",width = 18, height = 12, units = "cm", res = 300)
  plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                      "Module colors",
                      dendroLabels = FALSE, hang = 0.03,
                      addGuide = TRUE, guideHang = 0.05)
  dev.off()
  
  moduleLabels <- net$colors
  moduleColors <- labels2colors(net$colors)
  table(moduleColors)
  # Output4： Protein ID and expression with module information 
  pro2module <- data.frame(proteinid = colnames(expr), module = moduleColors, t(expr))
  write.table(pro2module, file = "Module.Protein.xls", sep = "\t", col.names = T, row.names = F, quote = F)
  
  #=======================================================================#
  
  # Quantifying module–trait associations
  # calculate module Eigengenes in protein samples(ME矩阵)
  MEs0 <- moduleEigengenes(expr, moduleColors)$eigengenes
  MEs <- orderMEs(MEs0)
  
  # calculate the corrlation between ME matrix and trait matrix and cor-test
  nGenes <- ncol(expr)
  nSamples <- nrow(expr)
  moduleTraitCor <- cor(MEs, Traits, use = "p")
  moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples)
  
  # Display correlation values within a heatmap plot
  textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                      signif(moduleTraitPvalue, 1), ")", sep = "")
  dim(textMatrix) <- dim(moduleTraitCor)
  png(filename = "Module-trait.relationships.png",width =25, height = 25, units = "cm", res = 300)
  par(mar = c(6, 8.5, 3, 3))
  labeledHeatmap(Matrix = moduleTraitCor,
                 xLabels = names(Traits),
                 yLabels = names(MEs),
                 ySymbols = names(MEs),
                 colorLabels = FALSE,
                 colors = blueWhiteRed(50),
                 textMatrix = textMatrix,
                 setStdMargins = FALSE,
                 cex.text = 0.5,
                 zlim = c(-1,1),
                 main = paste("Module-trait relationships"))
  dev.off()
  
  #=======================================================================#
  
  # Calculate topological overlap anew
  dissTOM = 1-TOMsimilarityFromExpr(expr, power = power, corType = "pearson")
  
  # Transform dissTOM with a power to make moderately strong connections more visible in the heatmap
  plotTOM = dissTOM^7
  
  # Set diagonal to NA for a nicer plot
  diag(plotTOM) = NA
  
  # Cprotein the plot function
  png(filename = "ProteinNetwork_heatmap_plot.png" ,width =25, height = 20, units = "cm", res = 300)
  geneTree <- net$dendrograms[[1]]
  # sizeGrWindow(9,9)
  TOMplot(plotTOM, geneTree, moduleColors, main = "Network heatmap plot, all proteins")
  dev.off()
  
  #======================Mudule_Enrichment Directory======================#
  
  Module.Enrichment.path <- createdir(paste0(wgcna_path, "/Module_Enrichment"))
  setwd(Module.Enrichment.path)
  plyr::d_ply(pro2module, "module", function(x){
    folder <- as.character(x[1,2])
    dir.create(folder)
    setwd(folder)
    
    write.table(x["proteinid"], file = "diff_list.txt", col.names = F, row.names = F, quote = F)
    
    setwd("../")
  })
  setwd(wgcna_path)
  if(ncol(MEs)<=3){
    print("The module is too small, So Eigengene.dendrogram.heatmap.png can not to be drawed!")
  }else{
    # Just Module eigengene without trait
    png(filename = "Eigengene.dendrogram.heatmap.png", width =25, height = 25, units = "cm", res = 300)
    par(cex = 0.9)
    plotEigengeneNetworks(MEs, 
                          setLabels = "", 
                          #plotDendrograms = FALSE,
                          marDendro = c(0,8,1,2),
                          marHeatmap = c(8,8,1,2),
                          # plotDendrograms = FALSE,
                          xLabelsAngle = 90)
    dev.off()
  }
  
  # Output5： Module Eigengenes in each sample
  res_ME <- data.frame(sampleid = rownames(expr), MEs)
  write.table(res_ME, file = "Module.Eigengenes.xls", sep = "\t", col.names = T, row.names = F, quote = F)
  
  modNames <- substring(names(MEs), 3)
  geneModuleMembership <- as.data.frame(cor(expr, MEs, use = "p"))
  MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
  geneTraitSignificance <- as.data.frame(cor(expr, Traits, use = "p"))
  geneTraitPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
  
  Protein.relationship.path <- createdir("Protein_relationship")
  
  for(select_trait in colnames(Traits)){
    temp.path <- createdir(paste0("Protein_relationship/", select_trait))
    setwd(temp.path)
    trait_column <- match(select_trait, colnames(Traits))
    
    for(selet_module in modNames){
      module_column <- match(selet_module, modNames)
      
      # extract specified model genes
      moduleGenes = moduleColors == selet_module
      
      # Display the genes highy related with model and trait
      png(filename = paste0(selet_module, ".moduel.", "GS_vs_MM.png"), width =20, height = 15, units = "cm", res = 300)
      
      if (selet_module == "lightcyan"){
        col <- "cyan"
      }else{
        col <- selet_module
      }
      
      verboseScatterplot(abs(geneModuleMembership[moduleGenes, module_column]),
                         abs(geneTraitSignificance[moduleGenes, trait_column]),
                         xlab = paste("Module Membership in", selet_module, "module"),
                         ylab = paste("Protein significance for", select_trait),
                         main = paste("Module membership vs. protein significance\n"),
                         cex.main = 1, cex.lab = 1, cex.axis = 1, col = col)
      Scatterplot.data <- data.frame(GeneID = rownames(geneModuleMembership)[moduleGenes], 
                                     module = abs(geneModuleMembership[moduleGenes, module_column]),
                                     group = abs(geneTraitSignificance[moduleGenes, trait_column]), stringsAsFactors = FALSE)
      colnames(Scatterplot.data)[2:3] <- c(selet_module, select_trait)
      write.table(Scatterplot.data, file = paste0(selet_module, ".moduel.", "GS_vs_MM.xls"), quote = FALSE, sep = '\t', row.names = FALSE, col.names = TRUE)
      dev.off()
    }
    setwd(wgcna_path)
  }
  
  
  # Output6： Proteins with GS and MM value
  write.table(data.frame(proteinid = rownames(geneModuleMembership), geneModuleMembership), 
              file = "Protein_relationship/Protein_ModuleMembership.xls", sep = "\t", col.names = T, row.names = F, quote = F)
  write.table(data.frame(proteinid = rownames(geneTraitSignificance), geneTraitSignificance), 
              file = "Protein_relationship/Protein_GeneSignificance.xls", sep = "\t", col.names = T, row.names = F, quote = F)
  
  #=======================================================================#
  #=====================Protein_ModulePlot Directory======================#
  
  # Displaying module heatmap plot
  for(selet_module in modNames){
    ME <- MEs[, paste("ME", selet_module, sep="")]
    plotMat_matrix <- t(scale(expr[, moduleColors==selet_module]))
    Protein.ModulePlot.path <- createdir("Protein_ModulePlot")
    setwd(Protein.ModulePlot.path)
    
    png(filename = paste0(selet_module, ".module.heatmap_barplot.png"), width =30, height = 25, units = "cm", res = 300)  #原width =20 height = 20
    par(mfrow=c(2,1), mar=c(0.3, 5.5, 5, 2))
    plotMat(plotMat_matrix,
            nrgcols = 30, 
            rlabels = F,
            rcols= selet_module, 
            clabels = colnames(plotMat_matrix), 
            main = "",
            cex.main = 1)
    
    par(mar=c(5, 4.2, 0, 0.7))
    barplot(ME, col=selet_module, 
            main="", cex.main=2,
            ylab="Eigenprotein expression",
            xlab=paste0(selet_module, " module"))
    
    dev.off()
    setwd(wgcna_path)
  }
  
  
  #=======================================================================#
  #====================Module_visualization Directory=====================#
  
  # Exporting to Cytoscape
  TOM <- TOMsimilarityFromExpr(expr, power = power, corType = "pearson")
  probes <- names(expr)
  
  Module.visualization.path <- createdir("Module_visualization")
  setwd(Module.visualization.path)
  
  for(selet_module in modNames){
    inModule <- is.finite(match(moduleColors, selet_module))
    modProbes <- probes[inModule]
    
    # Select the corresponding Topological Overlap
    modTOM <- TOM[inModule, inModule]
    dimnames(modTOM) = list(modProbes, modProbes)
    
    cyt = exportNetworkToCytoscape(modTOM,
                                   edgeFile = paste("CytoscapeInput-edges-", paste(selet_module, collapse="-"), ".txt", sep=""),
                                   # nodeFile = paste("CytoscapeInput-nodes-", paste(selet_module, collapse="-"), ".txt", sep=""),
                                   weighted = TRUE,
                                   threshold = 0.02,
                                   nodeNames = modProbes,
                                   # altNodeNames = modGenes,
                                   nodeAttr = moduleColors[inModule])
    data_pro <- graph.data.frame(cyt[[1]][,1:2])
    V(data_pro)$frame.color <- "#5C5C5C"
    V(data_pro)$shape <- "circle"
    d_pro <- igraph::degree(data_pro)
    V(data_pro)$size <- d_pro/max(d_pro)*4+3
    V(data_pro)$label.cex <- 0.2
    V(data_pro)$label.color <- "black"
    V(data_pro)$edge.color <- "black"
    V(data_pro)$color <- selet_module
    png(paste0(selet_module, "_ppi.png"),width = 48,height = 25,units = "cm",res = 400)
    par(mar=c(.1,.1,.1,.1))
    if(length(d_pro)>=1000){
      plot.igraph(data_pro,edge.arrow.size=0,layout=layout_with_kk)
    }else{
      plot.igraph(data_pro,edge.arrow.size=0,layout=layout.fruchterman.reingold)
    }
    dev.off()
    pdf(file=paste0(selet_module, "_ppi.pdf"),width = 16, height=8)
    par(mar=c(.1,.1,.1,.1))
    if(length(d_pro)>=1000){
      plot.igraph(data_pro,edge.arrow.size=0,layout=layout_with_kk)
    }else{
      plot.igraph(data_pro,edge.arrow.size=0,layout=layout.fruchterman.reingold)
    }
    dev.off()
  }
  setwd(path)
}


#PCA绘图
# ******************************************************************************************
colpalette <- c("#1d953f", "#102b6a", "#c77eb5", "#ffce7b", "#2585a6", "purple", "#e0861a", "#d71345", "#6b473c", "#78a355", "#fdb933", "#5e7c85", "#411445", "#c37e00", "#bed742", "#009ad6", "#9d9087", "#aa2116", "#225a1f", "#f3715c", "#7bbfea", "#dbce8f", "#f8aba6", "#778899", "#2F4F4F", "#2E8B57", "#8B6969", "#EE2C2C", "#6495ED", "#87CEEB", "#0000CD", "#63B8FF", "#006400", "#00FF7F", "#9400D3", "#FFAEB9", "#8B5A2B", "#FFFF00", "#BDB76B", "#FF1493")
colpalette1 <- c("#1d953f","#102b6a")

###############################################################
Draw_score3d <- function(modelx = compute_pcaQC,picname = picname,xnumb = 1,ynumb = 2,outpath = pca.path,appearance = attribute_QC){
  print(compute_pcaQC)
  print(attribute_QC)
    ploMN <- getScoreMN(modelx)
    print(ploMN)
    ID <- rownames(ploMN)
    ploMN_out <- data.frame(ID,ploMN,check.names=F)
    #write.table(ploMN_out,paste0(outpath,"Score_",picname,".xls"),sep = "\t",row.names = F)
    ploMN <- as.data.frame(ploMN[,c(xnumb,ynumb)])
    xname = paste0("t[", xnumb, "] (",round(modelx@modelDF[1, "R2X"] * 100),"%)")
    yname = paste0("t[", ynumb, "] (",round(modelx@modelDF[2, "R2X"] * 100),"%)")
  
  colnames(ploMN) <- c(paste0("p",xnumb),paste0("p",ynumb))
  match_sample <- match(appearance$V2, rownames(ploMN))
  ploMN_temp <- ploMN[match_sample,]
  dat_ploMN <- data.frame(ploMN_temp, appearance, check.names = F)
  dat_ploMN$V3 = factor(dat_ploMN$V3,levels = unique(dat_ploMN$V3))
  colorss <- appearance$color
  shapess <- appearance$shape
  #uniq.cols <- unique(dat_ploMN[,c(4,6)])$color
  #uniq.pchs <- unique(dat_ploMN[,c(5,6)])$shape
  #legend.nm <- unique(as.character(dat_ploMN$group))
  #if (length(uniq.cols) > 1) {
  #    names(uniq.cols) <- legend.nm
  #}
  ###hotFisN <- (nrow(ploMN) - 1) * 2 * (nrow(ploMN )^2 - 1) / (nrow(ploMN) * nrow(ploMN) * (nrow(ploMN) - 2)) * qf(0.95, 2, nrow(ploMN) - 2)
  #xy <- as.data.frame (dataEllipse(dat_ploMN[,1],dat_ploMN[,2],levels=0.95,draw = FALSE ))
  #colnames(xy) <- c("x","y")
  #x_range <- c(-1, 1) * max(1.05*max(abs(xy$x)), 1.2*max(abs(dat_ploMN[, 1])))
  #y_range <- c(-1, 1) * max(1.05*max(abs(xy$y)), 1.2*max(abs(dat_ploMN[, 2])))
  ################################   3D pca #################
  tryCatch({
    library(scatterplot3d)
    groupvs = appearance[,c("V2","V3")]
    colnames(groupvs) = c("ID","group")
    ploMN_out = ploMN_out[,c(1:3)]
    ddd_data = left_join(ploMN_out,groupvs,by="ID")
    #colors <- rainbow(8)
    colors <- colpalette[as.numeric(ddd_data$group)]
    print(paste0(outpath,picname,".png"))
    png(file = paste0(outpath,picname,".png"),width = 26,height = 26,units = "cm",res = 300)
    #png(file = paste0(outpath,picname,".png"),width = 26,height = 25)
    scatterplot3d(ddd_data[,2:4],grid=TRUE, color = colors,box=TRUE,xlab='t[1]',ylab='t[2]',zlab='t[3]',pch = 16,cex.axis=1,cex.lab=1.5,cex.symbols=3,main = "3D pca")
    legend("topright", legend = unique(ddd_data$group),col =  unique(colors), pch = 16,inset = -0.04,xpd= TRUE , horiz=TRUE,bty='n',cex=1)
    dev.off()
    pdf(file = paste0(outpath,picname,".pdf"),width = 13,height = 13)
    scatterplot3d(ddd_data[,2:4],grid=TRUE, color = colors,box=TRUE,xlab='t[1]',ylab='t[2]',zlab='t[3]',pch = 16,cex.axis=1,cex.lab=1.5,cex.symbols=3,main = "3D pca")
    legend("topright", legend = unique(ddd_data$group),col =  unique(colors), pch = 16,inset = -0.04,xpd= TRUE , horiz=TRUE,bty='n',cex=1)
    dev.off()
  },error=function(e){print(e)})
}
##############################################################
#traits信息，即分组信息 #01.07
samDF_QC <- samples[,2:3]
samDF_QC[,1] <- as.character(samDF_QC[,1])
samDF_QC[,2] <- as.character(samDF_QC[,2])
samDF_QC[,1] <- factor(samDF_QC[,1],levels = unique(samDF_QC[,1]))
samDF_QC[,2] <- factor(samDF_QC[,2],levels = unique(samDF_QC[,2]))
samDF <- dplyr::filter(samDF_QC, V3 != "QC")
samDF[,1] <- factor(samDF[,1],levels = unique(samDF[,1]))
samDF[,2] <- factor(samDF[,2],levels = unique(samDF[,2]))
#包含QC的PCA图(3D)
library(ropls)
func_attribute <- function(x){
  Rshape <- rbind(unique(as.numeric(x[,2])),c(15:25,1:14)) %>% t() %>% as.data.frame()
  shapelist <- Rshape$V2[as.numeric(x[,2])]
  attribute_QC <- data.frame(x,shape = shapelist,color = colpalette[as.numeric(x[,2])],check.names = FALSE)  #sample,group,shape,col
  attribute_QC$color <- as.vector(attribute_QC$color)
  return(attribute_QC)
}
attribute_QC <- func_attribute(samDF_QC)
temp_data<-temp.qc[,-1][c(rowSums(is.na(temp.qc[,-1]))/ncol(temp.qc[,-1]))<0.5,]
#pca_data<-as.data.frame(2^(impute.knn(as.matrix(log2(temp_data)))$data)) %>% log2()
xMN_QC <- t(temp_data)
compute_pcaQC <- opls(x = xMN_QC,
                      predI = NA,     # 选择预测成分数predI，PCA and PLS(-DA)默认NA自动选择； OPLS(-DA)，通常为1 
                      orthoI = 0,     # 正交主成分数，PCA and PLS(-DA)默认为0，其他为OPLS(-DA)，仅限OPLS(-DA)设置为NA自动选择(最多九个)
                      testL = FALSE,scaleC= "standard",plotL = FALSE,crossvalI = 7) 
if (getSummaryDF(compute_pcaQC)$pre == 1){
  compute_pcaQC  <- opls(xMN_QC,  predI = 2,orthoI = 0,testL = FALSE,scaleC= "standard",plotL = FALSE,crossvalI = 7)
}else{
  compute_pcaQC  <- compute_pcaQC
}
pca.path <- createdir(paste0(getwd(), '/PCA_QC/'))
Draw_score3d(modelx = compute_pcaQC,picname = "PCA",xnumb = 1,ynumb = 2,outpath = pca.path,appearance = attribute_QC)
orgin.path <- getwd()
setwd(orgin.path)


#不包含QC的PCA图
attribute <- func_attribute(samDF)
temp <- temp.qc[,samples[which(samples[,3] != "QC"),2]]
temp <- temp[c(rowSums(is.na(temp))/ncol(temp))<0.5,]
xMN <- t(temp)
compute_pca <- opls(x = xMN,
                      predI = NA,     # 选择预测成分数predI，PCA and PLS(-DA)默认NA自动选择； OPLS(-DA)，通常为1 
                      orthoI = 0,     # 正交主成分数，PCA and PLS(-DA)默认为0，其他为OPLS(-DA)，仅限OPLS(-DA)设置为NA自动选择(最多九个)
                      testL = FALSE,scaleC= "standard",plotL = FALSE,crossvalI = 6) 
if (getSummaryDF(compute_pca)$pre == 1){
  compute_pca  <- opls(xMN_QC,  predI = 2,orthoI = 0,testL = FALSE,scaleC= "standard",plotL = FALSE,crossvalI = 7)
}else{
  compute_pca  <- compute_pca
}
pca.path <- createdir(paste0(getwd(), '/PCA/'))
Draw_score3d(modelx = compute_pca,picname = "PCA",xnumb = 1,ynumb = 2,outpath = pca.path,appearance = attribute)
setwd(orgin.path)

#QC做相关性散点图
QCdata <- as.matrix(temp.qc[,samples[which(samples[,3] == "QC"),2]])
color_panel<-function(x,y){
  r <- cor(x, y,use="complete.obs",method = "pearson")
  col.num <- lapply(r, function(x){return(ifelse(x <= 0.7, 1, round((x-0.7)*1000,0)))}) %>% unlist()
  reg <- par("usr")
  rect(reg[1], reg[3], reg[2], reg[4],
       col = color_cor[col.num])
  points(x, y,cex = 0.5)
}
panel.cor <- function(x, y){
  r <- cor(x, y,use="complete.obs",method = "pearson")
  col.num <- lapply(r, function(x){return(ifelse(x <= 0.7, 1, round((x-0.7)*1000,0)))}) %>% unlist()
  reg <- par("usr")
  rect(reg[1], reg[3], reg[2], reg[4],
       col = color_cor[col.num])
  par(usr = c(0, 1, 0, 1))
  txt <- round(r,3)
  text(0.5, 0.5, txt, cex= r*2*ifelse(ncol(QCdata) >= 10,10/ncol(QCdata),1),col = "#545454")
}

cor_mat <- cor(log2(QCdata),
               use="pairwise.complete.obs",
               method = "pearson")
max_cor <- max(as.vector(cor_mat)[(as.vector(cor_mat)!=1)&(as.vector(cor_mat)!="1")])
diff_unit<-max_cor-min(cor_mat)
color_cor<-colorRampPalette(c("green", "yellow", "red"))(300)

color.bar <- function(lut, min, max=-min, nticks=11, ticks=seq(min, max, len=nticks), title='') {
  scale = (length(lut)-1)/(max-min)
  dev.new(width=1.75, height=5)
  plot(c(0,10), c(min,max), type='n', bty='n', xaxt='n', xlab='', yaxt='n', ylab='', main=title)
  axis(2, ticks, las=1)
  for (i in 1:(length(lut)-1)) {
    y = (i-1)/scale + min
    rect(0,y,10,y+1/scale, col=lut[i], border=NA)
  }
}
library(fields)
p<-myplot({
  pairs(log2(QCdata),
        gap=0,
        lower.panel = panel.cor,
        panel = color_panel,
        oma=c(6,6,6,10))
  temp_mat<-cor_mat
  diag(temp_mat)<-NA
  
  par(xpd=NA)
  image.plot(legend.only=T, zlim=range(0.7,1), col=color_cor,legend.lab="")
})
plotsave(p,file = paste0(getwd(),"/Evaluation/correlation.png"),
         width = 20,
         height = 20,
         units = "cm",
         dpi=300)
plotsave(p,file = paste0(getwd(),"/Evaluation/correlation.pdf"),
         width = 20,
         height = 20,
         units = "cm",
         dpi=300)

#QC的CV图
alldata_QC <- temp.qc[,samples[which(samples[,3] == "QC"),2]]
QC <- alldata_QC[(ncol(alldata_QC)-apply(alldata_QC,1,function(x){return(sum(!is.na(x)))}))==0,]
cv <- apply(QC,1,sd,na.rm=TRUE)/apply(QC, 1, mean, na.rm=TRUE)*100
median_cv <- as.character(round(median(cv),1))
file_cv = paste0(getwd(),"/Evaluation/CV ", median_cv, "%%.png")
png(filename = file_cv,width = 25,height = 18,units ="cm",bg="white",res=300)
boxplot(cv,names=c("QC"),col="white",ylab="Coefficient of variation(%)",xlab="Condition",
        cex=2,width = 0.95, outline=FALSE)
dev.off()
pdf(file = sub("\\.png",".pdf",file_cv),width = 15,height = 10)
boxplot(cv,names=c("QC"),col="white",ylab="Coefficient of variation(%)",xlab="Condition",
        cex=2,width = 0.95, outline=FALSE)
dev.off()

break.points <- c(seq(0,1,by=0.05))
Frequency <- table(cut(cv/100,break.points))
label <- levels(cut(cv/100,break.points))
x <- data.frame(label,as.vector(Frequency),type=rep("The CV of QC Distribution",length(Frequency)),stringsAsFactors = F)
colnames(x) <- c("Label","Frequency","type")
x$Label <- factor(x$Label,levels = x$Label)
p <- ggplot(x,aes(x=Label,y=Frequency))+geom_bar(stat = "identity",width = 1,color="black", fill="white")+ theme_bw() +
  labs(x="CV",y="Density")+
  theme(
    plot.margin = unit(c(1,2,1,2),"cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.title.x = element_text(size = 13,vjust = -5),
    axis.title.y = element_text(size = 13,vjust = 8),
    axis.text.y = element_text(size = 11, family = ""),
    axis.line.y = element_line(size = 0.5),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 20)
  )+scale_y_continuous(limits = c(0,max(x$Frequency)*1.1))+
  scale_x_discrete(expand = c(0.05,0.05))+
  facet_grid(cols = vars(type), scales = "free", space = "free")

p <- ggdraw(p)
for (i in 1:6) {
  p <- p + annotate("segment",x=0.1708+(i-1)*0.1437,y=0.095,xend = 0.1708+(i-1)*0.1437,yend = 0.102) + 
    draw_label(0.2*(i-1),x=0.1708+(i-1)*0.1437,y=0.08,size = 11)
}
p <- p + annotate("segment",x=0.3145,y=0.102,xend = 0.3145,yend = 0.85, color = "red")
ggsave(filename = str_c(path, '/Evaluation/QC_CV.png'), plot = p,
       device = "png",width = 22,height = 16,units ="cm",dpi=300)
ggsave(str_c(path, '/Evaluation/QC_CV.pdf'),plot = p,device = "pdf",width = 8.64,height = 6.2)

dot.plot <- function(dif){
  pvalue <- dif[order(dif$`t test p value`),ncol(dif)]
  x <- dif[order(dif$`t test p value`),c(1,(fixlength+1):(ncol(dif)-2))]
  x <- head(x[,-grep("average ", colnames(x))],9)
  library(grid)
  define_region <- function(row, col){ 
    viewport(layout.pos.row = row, layout.pos.col = col)
  }
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(nrow=3, ncol=3)))
  for (i in 1:nrow(x)) {
    r <- data.frame(num = unlist(log2(x[i,2:ncol(x)])), type = samples[colnames(x)[2:ncol(x)],3], stringsAsFactors = FALSE)
    r <- na.omit(r)
    r$type <- factor(r$type, levels = unique(r$type))
    r.mean <- plyr::ddply(r, "type", function(x){mean(x[,1],na.rm=TRUE)})
    r.mean$type <- levels(r.mean$type)
    r$class <- x[i,1]
    mylabel <- ifelse(pvalue[i] < 0.001,"***",ifelse(pvalue[i] < 0.01,"**","*"))
    p1 <- ggplot(r, aes(x=type, y=num, fill=type))+
      geom_dotplot(binaxis = "y",stackdir = "center", position = "dodge",binwidth = 0.15)+
      scale_fill_manual(values=c("red", "blue"))+
      labs(x = "Groups", y = "log2(Abundance)")+
      theme_bw()+
      scale_y_continuous(limits = c(min(r$num)*0.98,max(r$num)*1.05))+
      theme(axis.title = element_blank(),
            panel.background = element_blank(),
            panel.grid = element_blank(),
            strip.text = element_text(size = 12),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            axis.title.x = element_text(size = 10),
            axis.title.y = element_blank(),
      )+
      guides(fill=guide_legend(title="Groups"))+
      facet_grid(cols = vars(class), scales = "free", space = "free")+
      geom_segment(data = r.mean, aes(x=c(1,2)-0.25,xend=c(1,2)+0.25,y=V1,yend=V1))+
      geom_segment(aes(x=1,xend=2,y=max(num)*1.02,yend=max(num)*1.02),size=1)+
      geom_text(aes(x=1.5,y=max(num)*1.03),label=mylabel)
    print(p1, vp=define_region(row=ceiling(i/3), col=ifelse(i<=3,i,ifelse(i%%3==0,3,i%%3))))
  }
}

bardata$type <- factor(bardata$type, levels = unique(bardata$type))

#### identifications ####
iden.plot <- function(identifications, path){
  identifications$type <- factor(identifications$type, levels = unique(identifications$type))
  identifications$class <- "Number of protein identifications"
  color <- c("red", "blue")
  p <- ggplot(identifications, aes(x=type, y=count)) +
    stat_boxplot(geom = 'errorbar',colour = color, width = 0.5)+
    geom_boxplot(colour = color)+
    stat_compare_means(comparisons = list(levels(identifications$type)),method = "t.test",label = "p.signif", 
                       label.y = max(identifications$count)*1.05, size = 5)+
    stat_compare_means(method = "t.test",label = "p.format", label.y = max(identifications$count)*1.04,label.x = 1.38, size = 8)+
    geom_jitter(color=color[as.numeric(identifications$type)], size=2, alpha=0.9)+
    labs(x = "Groups", y = "Number of protein identifications") +
    theme_bw()+
    scale_y_continuous(limits = c(min(identifications$count)*0.98,max(identifications$count)*1.05))+
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      axis.line.x = element_line(size = 0.5),
      axis.line.y = element_line(size = 0.5),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title.x=element_text(size = 13,vjust = -1), 
      axis.title.y=element_text(size = 13,margin = margin(0,0.5,0,0,"cm")),
      strip.text = element_text(size = 20),
      plot.margin = unit(c(1.5,2,1.5,2),"lines")
    )+facet_grid(cols = vars(class), scales = "free", space = "free")
  
  ggsave(filename = str_c(path,'/Identifications_boxplot.png'), plot = p,
         device = "png",width = 18,height = 22,units ="cm",dpi=300)
  ggsave(str_c(path, '/Identifications_boxplot.pdf'),plot = p,device = "pdf",width = 7,height = 10)
}

# 生成附件3_蛋白质定量和差异分析列表
# ******************************************************************************************
groupVs <- read.table('groupvs.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE, stringsAsFactors = FALSE)
record <- c("group","Increased","Decreased","all")  #存储各个比较组的差异蛋白数目和各个比较组的相关系数

#不包含有无的列表（常规的）
wb <- createWorkbook()

#包含有无的列表（以防万一的）
wb1 <- createWorkbook()

#形成diff_display.png的准备数据
diff_display <- data.frame(group="group",seqs=1,col="a")

path_vol <- createdir(paste0(getwd(), '/Volcano'))
path.ratio <- createdir(paste0(getwd(), '/Ratio_distribution'))

for (i in 1:nrow(groupVs)) {
  difPath <- createdir(paste0(getwd(),"/",groupVs[i,1]))
  group1 <- unlist(strsplit(groupVs[i,1], "_vs_"))[1]
  if(grepl("\\+",group1)){
    LFQ_1 <- LFQ[, filter(samples, V3 %in% strsplit(group1, "\\+")[[1]])[,2]]
  }else{
    LFQ_1 <- LFQ[, samples[which(samples[,3] == group1),2]]
  }
  group2 <- unlist(strsplit(groupVs[i,1], "_vs_"))[2]
  if(grepl("\\+",group2)){
    LFQ_2 <- LFQ[, filter(samples, V3 %in% strsplit(group2, "\\+")[[1]])[,2]]
  }else{
    LFQ_2 <- LFQ[, samples[which(samples[,3] == group2),2]]
  }
  iden.num <- rbind(bardata[filter(samples,V3==group1)[,2],],bardata[filter(samples,V3==group2)[,2],])

  iden.plot(iden.num, difPath)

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
  
  pvalue<-c()          #用于存储p值
  if(groupVs[i,2] == "n"){
    for(j in 1:nrow(dif)){
      pvalue[j] <- t.test(LFQ_1[quantify_flag,][j,],LFQ_2[quantify_flag,][j,],paired=FALSE,var.equal = TRUE)$p.value
    }
  }else{
    for(j in 1:nrow(dif)){
      if(length(intersect(which(!is.na(LFQ_1[quantify_flag,][j,])),which(!is.na(LFQ_2[quantify_flag,][j,])))) >= 2){
        pvalue[j] <- t.test(as.numeric(LFQ_1[quantify_flag,][j,]),
                            as.numeric(LFQ_2[quantify_flag,][j,]),paired=TRUE,var.equal = TRUE)$p.value
      }else{
        pvalue[j] <- 1
      }
    }
  }
  
  dif$"t test p value" <- pvalue
  #排序
  dif1 <- subset(dif,(dif[,ncol(dif)-1]>fc|dif[,ncol(dif)-1]<(1/fc))&dif[,ncol(dif)]<0.05)
  dif1 <- dif1[order(-dif1[,ncol(dif1)-1]),]
  #绘制前9个差异蛋白的定量表达散点图
  png(filename = paste0(difPath, "/differential_expression.png"),width = 33,height = 16,units ="cm",bg="white",res=300)
  dot.plot(dif1)
  dev.off()
  pdf(file =paste0(difPath, "/differential_expression.pdf"),width = 19, height = 8)
  dot.plot(dif1)
  dev.off()
  
  len1 <- nrow(subset(dif1,dif1[,ncol(dif1)-1]>fc))
  len2 <- nrow(dif1)-len1
  dif <- rbind(dif1, subset(dif,dif[,ncol(dif)-1]<=fc&dif[,ncol(dif)-1]>=(1/fc)&dif[,ncol(dif)]<0.05),subset(dif,dif[,ncol(dif)]>=0.05))
  
  #dif.annot <- finalr[dif[,1],]
  #write.table(dif.annot, paste0(difPath,"/names.xls"),row.names=FALSE,col.names=TRUE,sep="\t",quote=F)
  
  #有无
  uniq <- data.frame(new_protein[uniq_quantify_flag,1:fixlength],LFQ_1[uniq_quantify_flag,],LFQ_2[uniq_quantify_flag,],stringsAsFactors = F,check.names = F)
  
  write.table(dif1[,1], paste0(difPath,"/diff_list.txt"), row.names=F, col.names=F, quote=F) #输出diff_list
  
  #形成diff_display
  zj <- data.frame(group=rep(groupVs[i,1],4),seqs=c(sum(dif1[,ncol(dif1)-1]>10), sum(dif1[,ncol(dif1)-1]<10&dif1[,ncol(dif1)-1]>fc),
                                                    sum(dif1[,ncol(dif1)-1]>0.1&dif1[,ncol(dif1)-1]<1/fc), sum(dif1[,ncol(dif1)-1]<0.1)),
                   col=c("xu","u","d","xd"))
  diff_display <- rbind(diff_display,zj)
  
  #cluster输出
  cluster_path <- createdir(paste0(difPath,"/CLUSTER"))
  if(nrow(dif1)<5){
    write.table("差异蛋白数目少，无法进行聚类分析",paste(cluster_path,"/备注.txt",sep=""),row.names=F,col.names=F,quote=F)
  }else{
    cluster <- data.frame(ID = dif1[,1], dif1[,filter(samples, V3 %in% strsplit(group1, "\\+")[[1]])[,2]],
                          dif1[,filter(samples, V3 %in% strsplit(group2, "\\+")[[1]])[,2]], 
                          stringsAsFactors = FALSE,check.names = FALSE)
    write.table(cluster,file=paste(cluster_path,"/1.txt",sep=""),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    cluster <- matrix(as.numeric(as.matrix(cluster[,-1])),nrow=nrow(cluster),dimnames=list(dif1[,1],colnames(cluster)[-1]))
    cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
    cluster <- data.frame(ID=dif1[,1],cluster,stringsAsFactors = F,check.names = F)
    write.table(cluster,file=paste0(cluster_path,"/cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
  }
  
  #annot输出
  annot_dif <- dif1[,c(1, (ncol(dif1)-1):ncol(dif1))]
  write.table(annot_dif, paste0(difPath, "/1.txt"), sep='\t', row.names=F, col.names=T, quote=F)
  
  # Volcano plot  (判断2组样品绘制VolcanoPlot)
  # ********************************************************************************************
  logFC<-log2(dif[,ncol(dif)-1])                                                          # 倍数列名设置为FC
  PValue<-(-log10(dif$"t test p value"))                                                 # P值列名设置为Pvalue
  
  
  cols <- factor(ifelse(PValue > -log10(0.05)&abs(logFC) > log2(fc),ifelse( logFC> log2(fc),'up','down'),'unchange'),levels = c("unchange","down","up"))
  mycols <- c("up" = "red", "down" = "blue", "unchange" = "grey")
  levels(cols) <- c("unchange","down","up")
  xmax<-max(abs(logFC),na.rm = TRUE)
  volresult <- data.frame(logFC=logFC, pvalue=PValue, mcols=cols,name=rep("Volcano Plot",length(logFC)),stringsAsFactors = F)
  
  #pvalue升序排序
  increase.pvalue <- order(-volresult$pvalue)
  volresult$label <- ""
  gene.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10),3]
  pro.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10),1]
  gene.label[is.na(gene.label)|gene.label==""] <- pro.label[which(is.na(gene.label)|gene.label=="")]
  volresult$label[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10)] <- gene.label
  gene.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10),3]
  pro.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10),1]
  gene.label[is.na(gene.label)|gene.label==""] <- pro.label[which(is.na(gene.label)|gene.label=="")]
  volresult$label[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10)] <- gene.label
  
  if (database == "n"){
    #pvalue升序排序
    increase.pvalue <- order(-volresult$pvalue)
    volresult$label <- ""
    gene.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10),3]
    pro.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10),1]
    #gene.label[is.na(gene.label)|gene.label==""] <- pro.label[which(is.na(gene.label)|gene.label=="")]
    volresult$label[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10)] <- pro.label
    gene.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10),3]
    pro.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10),1]
    #gene.label[is.na(gene.label)|gene.label==""] <- pro.label[which(is.na(gene.label)|gene.label=="")]
    volresult$label[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10)] <- pro.label
  }  
  
  p <- ggplot(data = volresult, aes(x = logFC, y = pvalue, color = cols))+geom_point(alpha=0.8, size = 1.5)+
    geom_text_repel(aes(x = logFC,y= pvalue,label=label),show.legend = FALSE)+
    scale_color_manual(values = mycols)+
    xlim(-xmax-1, xmax+1)+theme_bw(base_size = 18) + 
    labs(y = "-log10(p-value)", x = paste("log2(",group1,"/",group2,")",sep="")) +
    theme(axis.title = element_text(size = 12))+
    guides(colour = guide_legend(title = "Regulated Type", title.theme = element_text(size = 10), label.theme = element_text(size = 8)))+
    facet_grid(cols = vars(name), scales = "free", space = "free")
  ggsave(filename = paste0(path_vol,"/Volcano_Plot_",group1,"_vs_",group2,".png"), plot = p,
         device = "png",width = 18,height = 12,units ="cm",dpi=300)
  ggsave(paste0(path_vol,"/Volcano_Plot_",group1,"_vs_",group2,".pdf"),plot = p,device = "pdf",width = 9,height = 6)
  
  # 绘制丰度比(Ratio)分布图
  # ********************************************************************************************
  Xlim <- ceiling(max(abs(range(logFC,na.rm=TRUE))))  # 确定坐标轴范围,取整函数:ceiling()是上取; floor()是下取
  pratio <- data.frame(lab=factor(levels(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1))),levels = levels(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1)))), #横坐标
                       freq=as.vector(table(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1)))), #频数
                       type=rep("Protein Ratio Distribution",length(seq(-Xlim,Xlim+0.1,by=0.1))-1),stringsAsFactors = F)
  stick <- -Xlim 
  tmp <- -Xlim
  for (j in 1:10){
    tmp <- tmp + Xlim/5
    A<-rep(" ",Xlim*2-1)
    stick <- c(stick,A,round(tmp,1))
  }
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
  ggsave(filename = paste0(path.ratio,"/Ratio_Distribution_",group1,"_vs_",group2,".png"), plot = p,
         device = "png",width = 23,height = 12,units ="cm",dpi=300)
  ggsave(paste0(path.ratio,"/Ratio_Distribution_",group1,"_vs_",group2,".pdf"),plot = p,device = "pdf",width = 11,height = 6)
  
  #输出excel
  #标色参数
  sty1<-createStyle(fgFill="red")
  sty2<-createStyle(fgFill="#92D050")
  sheet_width <- c(rep(12, fixlength), rep(12, ncol(dif) - fixlength))
  
  #形成差异sheet
  sheetname1<-paste0(groupVs[i,1],"显著性差异分析")
  sheetname1 <- ifelse(nchar(sheetname1)>31,substr(sheetname1,1,31),sheetname1)
  creatsheets(wb,sheetname1,sheet_width,nrow(dif),ncol(dif))
  addStyle(wb,sheetname1,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname1,createStyle(fgFill = "#4682B4"), rows = 1, cols = (1:ncol(dif))[-c(1:fixlength, grep("average", colnames(dif)), ncol(dif)-1, ncol(dif))], gridExpand = TRUE,stack=TRUE)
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
  writeData(wb, sheet=sheetname1, dif, colNames=TRUE, rowNames=FALSE)
  
  #记录差异蛋白的一些情况
  record<-rbind(record,c(groupVs[i,1], len1, len2, len1+len2))
  
  #wb2中形成相应的sheet
  creatsheets(wb1,sheetname1,sheet_width,nrow(dif),ncol(dif))
  #标色
  if(len1==0&len2!=0){
    addStyle(wb1, sheet=sheetname1, sty2, rows = 2:(len2+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  if(len1!=0&len2==0){
    addStyle(wb1, sheet=sheetname1, sty1, rows = 2:(len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  if(len1!=0&len2!=0){
    addStyle(wb1, sheet=sheetname1, sty1, rows = 2:(len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
    addStyle(wb1, sheet=sheetname1, sty2, rows = (len1+2):(len2+len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  #写入数据
  writeData(wb1, sheet=sheetname1, dif, colNames=TRUE, rowNames=FALSE)
  
  sheetname2<-paste0(groupVs[i,1],"有无差异分析")
  sheetname2 <- ifelse(nchar(sheetname2)>31,substr(sheetname2,1,31),sheetname2)
  sheet_width <- c(rep(12, fixlength), rep(15, ncol(uniq) - fixlength))
  creatsheets(wb1, sheetname2, sheet_width, nrow(uniq), ncol(uniq))
  
  #标色
  if(length(uniq_quantify_flag_up)==0&length(uniq_quantify_flag_down)!=0){
    addStyle(wb1, sheet=sheetname2, sty2, rows = 2:(length(uniq_quantify_flag_down)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
  }
  if(length(uniq_quantify_flag_up)!=0&length(uniq_quantify_flag_down)==0){
    addStyle(wb1, sheet=sheetname2, sty1, rows = 2:(length(uniq_quantify_flag_up)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
  }
  if(length(uniq_quantify_flag_up)!=0&length(uniq_quantify_flag_down)!=0){
    addStyle(wb1, sheet=sheetname2, sty1, rows = 2:(length(uniq_quantify_flag_up)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
    addStyle(wb1, sheet=sheetname2, sty2, rows = (length(uniq_quantify_flag_up)+2):(length(uniq_quantify_flag_down)+length(uniq_quantify_flag_up)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
  }
  #写入数据
  writeData(wb1,sheet=sheetname2,uniq,colNames=TRUE,rowNames=FALSE)
}

#oneway表格生成
file_oneway <- paste0(getwd(),"/oneway.txt")
if(file.exists(file_oneway)){
  oneway<-read.table(file_oneway,header = FALSE,sep = '\t',quote = "",stringsAsFactors = FALSE)
  for (i in 1:nrow(oneway)) {
    difPath <- createdir(paste0(getwd(),"/", paste0(gsub("\\|","_",oneway[i,1]), "_oneway")))
    LFQ_v <- c(1:nrow(new_protein))
    LFQ_G <- c(1:nrow(new_protein))
    pan_num <- c(1:nrow(new_protein))
    tmp<-c(1:nrow(new_protein)) #筛选大于一半通道有值的
    g <- unlist(strsplit(oneway[i,1],"\\|",perl = TRUE))
    for (j in 1:length(g)) {
      LFQ_t<-LFQ[, samples[which(samples[,3] == g[j]),2]]
      LFQ_v <- data.frame(LFQ_v,LFQ_t,stringsAsFactors = F,check.names = F)
      LFQ_t[!is.na(LFQ_t)] <- g[j]
      LFQ_G <- data.frame(LFQ_G,LFQ_t,stringsAsFactors = F,check.names = F)
      quant_num <- apply(LFQ_t, 1, function(x){return(sum(!is.na(x)))})
      pan_num <- data.frame(pan_num,quant_num,stringsAsFactors = F,check.names = F)
      tmp <- data.frame(tmp,apply(LFQ_t, 1, function(x){return(sum(!is.na(x))>(length(x)/2))}))
    }
    LFQ_v <- LFQ_v[,-1]
    LFQ_G <- LFQ_G[,-1]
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
    
    cluster_path <- createdir(paste0(difPath, "/CLUSTER"))
    write.table(dif[quant_pep,c(1,(fixlength+1):(ncol(dif)-2))],file=paste0(cluster_path,"/1.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    cluster <- dif[quant_pep,(fixlength+1):(ncol(dif)-2)]
    cluster <- matrix(as.matrix(cluster),nrow=nrow(cluster),dimnames=list(dif[quant_pep,1],colnames(cluster))) 
    cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
    cluster <- data.frame(ID=dif[quant_pep,1],cluster,stringsAsFactors = F,check.names = F)
    write.table(cluster,file=paste0(cluster_path,"/cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    annot<-dif[quant_pep,c(1,ncol(dif)-1,ncol(dif))]
    write.table(annot,paste(difPath,"/1.txt",sep=""),sep='\t',row.names=F,col.names=T,quote=F)
    
    sheet_width <- c(rep(8.83, fixlength), rep(15, ncol(dif) - fixlength))
    sheetname<-gsub("\\|","_",as.character(oneway[i,1]),perl = TRUE)
    sheetname <- ifelse(nchar(sheetname)>31,substr(sheetname,1,31),sheetname)
    creatsheets(wb,sheetname,sheet_width,nrow(dif),ncol(dif))
    addStyle(wb,sheetname,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):(ncol(dif)-2), gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#528B8B"), rows = 1, cols = (ncol(dif)-1):ncol(dif), gridExpand = TRUE,stack=TRUE)
    addStyle(wb, sheetname, createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(dif), gridExpand = TRUE,stack=TRUE)
    writeData(wb,sheet=sheetname,dif,colNames=TRUE,rowNames=FALSE)
    
    record <- rbind(record,c(paste0(gsub("\\|","_",oneway[i,1]), "_oneway"), "-", "-", nrow(cluster)))
    
    creatsheets(wb1, sheetname, sheet_width, nrow(dif), ncol(dif))
    writeData(wb1, sheet=sheetname, dif, colNames=TRUE, rowNames=FALSE)
  }
}

#twoway表格生成
file_twoway <- paste0(getwd(),"/twoway.txt")
if(file.exists(file_oneway)){
  twoway<-read.table(file_twoway,header = TRUE,sep = '\t',quote = "",stringsAsFactors = FALSE)
    difPath <- createdir(paste0(getwd(),"/", str_c(as.character(c(unique(twoway$group1),unique(twoway$group2))),collapse = "_"), "_twoway"))
#整理表格
    LFQ_v<-LFQ[, colnames(LFQ) %in% twoway$samples]
    g1 <- unique(twoway$group1)
    g2 <- unique(twoway$group2)
    LFQ_G1 <- c(1:nrow(new_protein))
    LFQ_G2 <- c(1:nrow(new_protein))
    pan_num1 <- c(1:nrow(new_protein))
    pan_num2 <- c(1:nrow(new_protein))
    tmp1<-c(1:nrow(new_protein)) #筛选大于一半通道有值的
    tmp2<-c(1:nrow(new_protein))
  for (j in 1:length(g1)) {
    LFQ_t <- LFQ_v[colnames(LFQ_v) %in%twoway$samples[twoway$group1 == g1[j]]]
    LFQ_t[!is.na(LFQ_t)] <- g1[j]
    LFQ_G1 <- data.frame(LFQ_G1,LFQ_t,stringsAsFactors = F,check.names = F)
    quant_num <- apply(LFQ_t, 1, function(x){return(sum(!is.na(x)))})
    pan_num1 <- data.frame(pan_num1,quant_num,stringsAsFactors = F,check.names = F)
    tmp1 <- data.frame(tmp1,apply(LFQ_t, 1, function(x){return(sum(!is.na(x))>(length(x)/2))}))
  }
    for (j in 1:length(g2)) {
      LFQ_t <- LFQ_v[colnames(LFQ_v) %in%twoway$samples[twoway$group2 == g2[j]]]
      LFQ_t[!is.na(LFQ_t)] <- g2[j]
      LFQ_G2 <- data.frame(LFQ_G2,LFQ_t,stringsAsFactors = F,check.names = F) 
      quant_num <- apply(LFQ_t, 1, function(x){return(sum(!is.na(x)))})
      pan_num2 <- data.frame(pan_num2,quant_num,stringsAsFactors = F,check.names = F)
      tmp2 <- data.frame(tmp2,apply(LFQ_t, 1, function(x){return(sum(!is.na(x))>(length(x)/2))}))
    }
    LFQ_G1 <- LFQ_G1[,-1]
    LFQ_G2 <- LFQ_G2[,-1]
    pan_num1 <- pan_num1[,-1]
    pan_num2 <- pan_num2[,-1]
    tmp1 <- tmp1[,-1]
    tmp2 <- tmp2[,-1]
    
    pvalue<-c()
    post_hoc<-c()
    for (j in 1:nrow(LFQ_v)) {
      if(sum(pan_num1[j,]>=2)>=2 && sum(pan_num2[j,]>=2)>=2){
        lamp<-data.frame(x=na.omit(as.numeric(LFQ_v[j,])),A=factor(na.omit(as.character(LFQ_G1[j,]))),
                         B=factor(na.omit(as.character(LFQ_G2[j,]))),stringsAsFactors = F,check.names = F)
        lamp.acv<-aov(x~A*B,data = lamp)
        a<-summary(lamp.acv)
        pvalue[j] <- a[[1]]$`Pr(>F)`[1]
        #post <- TukeyHSD(lamp.acv)
        # result <- ""
        # for (n in 1:nrow(post$A)) {
        #   if(post$A[n,4]<0.05){
        #     result <- paste(result,row.names(post$A)[n],sep = ";")
        #   }
        # }
        #  if(post$B[1,4]<0.05){
        #   result <- paste(result,row.names(post$B),sep = ";")
        # }
        # post_hoc[j] <- ifelse(result==""|pvalue[j]>0.05,'NA',substring(result,2))
      }else{
        pvalue[j] <- 1
        # post_hoc[j] <- 'NA'
      }
    }
    dif <- data.frame(new_protein[,c(1:fixlength)],LFQ_v,"Twoway ANOVA p value"=pvalue,#"post-hoc"=post_hoc,
                      stringsAsFactors = F,check.names = F)
    tmp <- tmp1 && tmp
    quant_pep <- intersect(which(apply(tmp1, 1, function(x){sum(x==TRUE)}) == ncol(tmp1)),which(apply(tmp2, 1, function(x){sum(x==TRUE)}) == ncol(tmp2)))
    quant_pep <- intersect(quant_pep,which(pvalue<0.05))
    write.table(dif[quant_pep,1],paste0(difPath,"/diff_list.txt"),row.names=F,col.names=F,quote=F)
    
    cluster_path <- createdir(paste0(difPath, "/CLUSTER"))
    write.table(dif[quant_pep,c(1,(fixlength+1):(ncol(dif)-1))],file=paste0(cluster_path,"/1.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    cluster <- dif[quant_pep,(fixlength+1):(ncol(dif)-1)]
    cluster <- matrix(as.matrix(cluster),nrow=nrow(cluster),dimnames=list(dif[quant_pep,1],colnames(cluster))) 
    cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
    cluster <- data.frame(ID=dif[quant_pep,1],cluster,stringsAsFactors = F,check.names = F)
    write.table(cluster,file=paste0(cluster_path,"/cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    annot<-dif[quant_pep,c(1,ncol(dif)-1,ncol(dif))]
    write.table(annot,paste(difPath,"/1.txt",sep=""),sep='\t',row.names=F,col.names=T,quote=F)
    
    sheet_width <- c(rep(8.83, fixlength), rep(15, ncol(dif) - fixlength))
    sheetname<-str_c(as.character(c(unique(twoway$group1),unique(twoway$group2))),collapse = "_")
    sheetname <- ifelse(nchar(sheetname)>31,substr(sheetname,1,31),sheetname)
    creatsheets(wb,sheetname,sheet_width,nrow(dif),ncol(dif))
    addStyle(wb,sheetname,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):(ncol(dif)-1), gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#528B8B"), rows = 1, cols = ncol(dif), gridExpand = TRUE,stack=TRUE)
    addStyle(wb, sheetname, createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(dif), gridExpand = TRUE,stack=TRUE)
    writeData(wb,sheet=sheetname,dif,colNames=TRUE,rowNames=FALSE)
    
    record <- rbind(record,c(paste0(gsub("\\|","_",oneway[i,1]), "_oneway"), "-", "-", nrow(cluster)))
    
    creatsheets(wb1, sheetname, sheet_width, nrow(dif), ncol(dif))
    writeData(wb1, sheet=sheetname, dif, colNames=TRUE, rowNames=FALSE)
}

saveWorkbook(wb, paste0(path_excel, "/附件3_蛋白质定量和差异分析列表.xlsx"), overwrite =TRUE)
saveWorkbook(wb1, "附件3_蛋白质定量和差异分析列表.xlsx", overwrite =TRUE)

#添加统计学参数
record <- rbind(record,c("",NA,NA,NA))
record <- rbind(record,c("统计学参数",NA,NA,NA))
record <- rbind(record,c("差异倍数",fc,NA,NA))
record <- rbind(record,c("附件1",nrow(new_protein),NA,NA))
record <- rbind(record,c("附件2",nrow(new_peptide),NA,NA))
wb <- createWorkbook() # 创建excel工作簿
addWorksheet(wb, "sheet1",gridLines = TRUE)
writeData(wb,sheet="sheet1",record,colNames=FALSE,rowNames=FALSE)
saveWorkbook(wb,"原始记录.xls",overwrite =TRUE)

#绘制差异蛋白展示图
if(nrow(diff_display)!=1){
  write.table(diff_display[-1,],file = paste0(path,"/Evaluation/diff_display.txt"),sep = "\t",row.names = FALSE, col.names =TRUE,quote=FALSE)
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
      r <- c(m,n,4,min(m,n))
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
    draw_label("Comparasions",x=0.88,y=0.85,size = 8)+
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
  png(filename = paste0(path,"/Evaluation/dif_display.png"),width = 15,height = 8,units ="cm",bg="white",res=300)
  print(gp)
  dev.off()
  pdf(file = paste0(path,"/Evaluation/dif_display.pdf"),width = 5.95,height = 3.1733)
  print(gp)
  dev.off()
}

