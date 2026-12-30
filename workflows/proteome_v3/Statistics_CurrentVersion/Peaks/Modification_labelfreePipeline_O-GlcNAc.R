library(actuar)
library(TeachingDemos) 
library(VennDiagram)
library(readxl)
library(data.table)
#windowsFonts(RMN=windowsFont("Times New Roman"),ARL=windowsFont("Arial"))
library(RColorBrewer)
library(openxlsx)
library(stringr)
library(dplyr)
library(ggplot2)
library(gtable)
library(grid)
library(cowplot)
suppressMessages(library(foreach))
suppressMessages(library(doSNOW))
suppressMessages(library(doParallel))
library(xml2)
library(httr)
library(jsonlite)
library(Biostrings)
library(rvest)
library(RCurl)
library(getopt)
library(RSQLite)

spec <- matrix(
  c("input.path",  "i", 1, "character", "路径,必填",
    "fc", "f", 2, "double",  "差异倍数（不填默认是2）",
    "database",  "d", 2, "character",  "数据库（不填默认是uniprot，填e代表emsenmble数据库，填n代表自建库），如果是uniprot不填就好了",
    "sig",  "s", 2, "character",  "填A代表用sigA计算p值，填B代表用sigB计算p值，不填就是t.test",
    "help",   "h", 0, "logical",  "This is Help!"),
  byrow=TRUE, ncol=5)
opt <- getopt(spec=spec)
if ( !is.null(opt$help) || is.null(opt$input.path)) {
  cat(getopt(spec, usage=TRUE))
  q(status=1)
}
path <- opt$input.path
# path <- "/database/qzhou/P20220100116/"
setwd(path)
fc <- ifelse(is.null(opt$fc), 2, opt$fc)
database <- ifelse(is.null(opt$database), "uniprot", opt$database)
median_val <- TRUE

args <- commandArgs()
script.path <- "/database/proteome/Statistics/Labelfree/"

#xfile <- dir(pattern = "txt")
filename <- "O-GlcNAc"#xfile[grep("Sites",xfile,fixed = F)]
#if(grepl("\\(", filename)){
#  type <- sub(" \\(.+$","",filename)
#}else{
type <- "oglc"
#}
xfile <- dir(pattern = "xlsx")
#pro <- xfile[grep("(protein)|(Protein)",xfile,fixed = F)]
pep <- xfile[grep("(peptide)|(Peptide)",xfile,fixed = F)]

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

#需要的一些函数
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

#生成motif
creat_motif <- function(x,path){
  motif <- c()
  for (i in 1:length(x)) {
    a <- unlist(strsplit(x[i],";",fixed = TRUE))
    for(j in 1:length(a)){
      motif <- c(motif,substr(a[j],10,22))
    }
  }
  write.table(motif,file = path,col.names = FALSE,row.names = FALSE,quote = F)
}

#读取标记名对应的样品名
samples<-read.table('samples.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)
if(ncol(samples) != 3){
  stop("现在samples.txt要输三列啦,输两列是出不来的!........重新跑吧")
}

# 读入PorteinGroups.txt文件
# *****************************************************************************************************************************************************
# protein<-read.table("proteinGroups.txt",header=T,sep="\t",fill=TRUE,quote = "",encoding='UTF-8',check.names=F,na.strings = "NA",stringsAsFactors = F)                         # 蛋白鉴定表(txt)  
# ProteinGroup <- protein[,c(grep("Protein IDs",colnames(protein),fixed=FALSE))]
# ProteinID<-c()
# for(i in 1:length(ProteinGroup)){
#   ProteinID[i]<-strsplit(ProteinGroup[i],";",fixed=TRUE)[[1]][1]           # 蛋白ID未处理干净
#   ProteinID[i] <- ifelse(grepl('\\|', ProteinID[i]), unlist(strsplit(ProteinID[i],"|",fixed=TRUE))[2], ProteinID[i])
# }
# ProteinSet <- data.frame("Protein"=ProteinID,"Mol weight [kDa]"=protein[,grep("weight",colnames(protein),fixed=FALSE)],"Sequence length"=protein$'Sequence length',
#                          stringsAsFactors=FALSE,check.names=F) %>% unique()
#ProteinSet <- subset(ProteinSet,Reverse != "+"&Contaminant!= "+")[,-(4:5)]

# *****************************************************************************************************************************************************
# 读入Sites.txt文件
# *****************************************************************************************************************************************************
pep <- "db.peptides.csv"
site <-read.table(pep, header = TRUE, sep = ",", comment.char = "*", check.names = F) 
colnames(site) <- str_replace_all(colnames(site), "Area", "Intensity")
#site <- as.data.frame(apply(site,2,as.character))
#Contaminant <- site[,c(grep("ontaminant",colnames(site),fixed=FALSE))] %>% na2null #注意列名差异由于可能有Contaminant和Potential contaminant，因此选用ontaminant
#Reverse <- site$Reverse %>% na2null
#LeadingProteins <- site$'Leading proteins'
Protein <- c()
for(i in 1:length(site$Accession)){
  a <- strsplit(as.character(site$Accession[i]), ":")[[1]][1]
  Protein[i] <- ifelse(grepl('\\|', a), unlist(strsplit(a,"|",fixed=TRUE))[1], a)
}

# for(i in 1:length(site$AScore)){
#   a <- unlist(strsplit(site$AScore[i], ';'))
#   site$'Amino acid'[i] <- paste(substr(a,1,1),collapse=";")
#   Position[i] <- substr(a[grep("^K.*$", a)],2,2)
# }
Position <- c()
if (type == "pho"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+79") == "character(0)"){
      Position[i] <- NA
    }else{
      pe <- str_replace_all(site$Peptide[i], "\\(\\+42.01\\)", "")
      aa <- substr(unlist(str_extract_all(pe, "[A-Z]\\(\\+79")),1,1)
      mod<- unlist(str_extract_all(site$Peptide[i], "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))"))
      seq <-site$Peptide[i] %>% str_replace_all("^[A-Z]\\.","")
      for(j in 1:length(mod)){
        if (mod[j] != 79.97){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+79",seq)[[1]][m]-8*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
if (type == "tpho"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+79") == "character(0)"){
      Position[i] <- NA
    }else{
      pe <- str_replace_all(site$Peptide[i], "\\(\\+42.01\\)", "")
      aa <- substr(unlist(str_extract_all(pe, "[A-Z]\\(\\+79")),1,1)
      mod<- unlist(str_extract_all(site$Peptide[i], "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))"))
      seq <-site$Peptide[i] %>% str_replace_all("^[A-Z]\\.","")
      for(j in 1:length(mod)){
        if (mod[j] != 79.98){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+79",seq)[[1]][m]-8*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
if (type == "ace"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+42") == "character(0)"){
      Position[i] <- NA
    }else{
      aa <- substr(unlist(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+42")),1,1)
      mod<- unlist(str_extract_all(site$Peptide[i], "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))"))
      seq <-site$Peptide[i] #%>% str_replace_all("\\.","")
      for(j in 1:length(mod)){
        if (mod[j] != 42.01){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+42",seq)[[1]][m]-8*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
if (type == "gly"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+114") == "character(0)"){
      Position[i] <- NA
    }else{
      aa <- substr(unlist(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+114")),1,1)
      mod<- unlist(str_extract_all(site$Peptide[i], "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))"))
      seq <-site$Peptide[i] #%>% str_replace_all("\\.","")
      for(j in 1:length(mod)){
        if (mod[j] != 114.04){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+114",seq)[[1]][m]-9*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
if (type == "suc"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+100") == "character(0)"){
      Position[i] <- NA
    }else{
      aa <- substr(unlist(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+100")),1,1)
      mod<- unlist(str_extract_all(site$Peptide[i], "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))"))
      seq <-site$Peptide[i] #%>% str_replace_all("\\.","")
      for(j in 1:length(mod)){
        if (mod[j] != 100.02){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+100",seq)[[1]][m]-9*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
if (type == "dea"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+2") == "character(0)"){
      Position[i] <- NA
    }else{
      aa <- substr(unlist(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+2")),1,1)
      mod<- unlist(str_extract_all(site$Peptide[i], "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))"))
      seq <-site$Peptide[i] #%>% str_replace_all("\\.","")
      for(j in 1:length(mod)){
        if (mod[j] != 2.99){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+2",seq)[[1]][m]-7*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
if (type == "mal"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+86") == "character(0)"){
      Position[i] <- NA
    }else{
      aa <- substr(unlist(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+86")),1,1)
      mod<- as.numeric(unlist(str_extract_all(site$Peptide[i], "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))")))
      seq <-site$Peptide[i] 
      for(j in 1:length(mod)){
        if (mod[j] != 86.00){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+86",seq)[[1]][m]-8*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
if (type == "oglc"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+203") == "character(0)"){
      Position[i] <- NA
    }else{
      pe <- str_replace_all(site$Peptide[i], "\\(\\+42.01\\)", "")
      aa <- substr(unlist(str_extract_all(pe, "[A-Z]\\(\\+203")),1,1)
      mod<- unlist(str_extract_all(site$Peptide[i], "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))"))
      seq <-site$Peptide[i] #%>% str_replace_all("\\.","")
      for(j in 1:length(mod)){
        if (mod[j] != 203.08){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+203",seq)[[1]][m]-9*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
if (type == "dim"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+28") == "character(0)"){
      Position[i] <- NA
    }else{
      aa <- substr(unlist(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+28")),1,1)
      mod<- unlist(str_extract_all(site$Peptide[i], "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))"))
      seq <-site$Peptide[i] #%>% str_replace_all("\\.","")
      for(j in 1:length(mod)){
        if (mod[j] != 28.03){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+28",seq)[[1]][m]-8*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
if (type == "mme"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+14") == "character(0)"){
      Position[i] <- NA
    }else{
      aa <- substr(unlist(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+14")),1,1)
      mod<- unlist(str_extract_all(site$Peptide[i], "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))"))
      seq <-site$Peptide[i] #%>% str_replace_all("\\.","")
      for(j in 1:length(mod)){
        if (mod[j] != 14.02){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+14",seq)[[1]][m]-8*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
if (type == "mdt"){
  for(i in 1:length(site$Peptide)){
    if(str_extract_all(site$PTM[i] , "(Methylation|Dimethylation|Trimethylation)") == "character(0)"){
      Position[i] <- NA
    }else{
      pe <- str_replace_all(site$Peptide[i], "\\(\\+42.01\\)", "")
      aa <- substr(unlist(str_extract_all(pe, "[A-Z]\\(\\+[0-9]")),1,1)
      aa <- aa[aa %in% c("K","R")]
      mod<- unlist(str_extract_all(pe, "(?<=\\(\\+)(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})(?=\\))"))
      seq <-pe #%>% str_replace_all("\\.","")
      for(j in 1:length(mod)){
        if (!(mod[j] %in% c(14.02,28.03,42.05))){
          seq<- str_replace_all(seq, str_c("\\(\\+",mod[j],"\\)"), "")
        }
      }
      pos <- c()  
      for(m in 1:length(aa)){  
        pos[m] <- gregexpr("\\(\\+",seq)[[1]][m]-8*(m-1)-1
      }
      Position[i] <- paste(pos,collapse=";")
    }
  }
}
LFQ<-c(1:nrow(site))   #将标记名变为变量名 保存在附件1中
LFQnames<-c("LFQ")        #3变量名
for (i in 1:nrow(samples)) {
  LFQ<-data.frame(LFQ,site[,grep(paste('^',"Intensity ",samples[i,1],'$',sep=""),colnames(site),fixed=F)],stringsAsFactors=FALSE,check.names=F)
  LFQnames[i+1]<-paste("Intensity ",samples[i,2],sep = "")
}
colnames(LFQ)<-LFQnames
LFQ<-subset(LFQ,select = -LFQ)
LFQ[LFQ==0] <- NA
#氨基酸
if (grepl("pho", type)){
  for(i in 1:length(site$Peptide)){
    pe <- str_replace_all(site$Peptide[i], "\\(\\+42.01\\)", "")
    a <- substr(unlist(str_extract_all(pe, "[A-Z]\\(\\+79")),1,1)
    site$'Amino acid'[i] <- paste(a,collapse=";")
  }
}else if(type == "ace"){
  for(i in 1:length(site$Peptide)){
    a <- substr(unlist(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+42")),1,1)
    site$'Amino acid'[i] <- paste(a,collapse=";")
  }
}else if(type == "mdt"){
  for(i in 1:length(site$Peptide)){
    pe <- str_replace_all(site$Peptide[i], "\\(\\+42.01\\)", "")
    a <- substr(unlist(str_extract_all(pe, "[A-Z]\\(\\+")),1,1)
    site$'Amino acid'[i] <- paste(a,collapse=";")
  }
}else if (type == "oglc"){
  for(i in 1:length(site$Peptide)){
    pe <- str_replace_all(site$Peptide[i], "\\(\\+42.01\\)", "")
    a <- substr(unlist(str_extract_all(pe, "[A-Z]\\(\\+203")),1,1)
    site$'Amino acid'[i] <- paste(a,collapse=";")
  }
}else{
  for(i in 1:length(site$Peptide)){
    a <- substr(unlist(str_extract_all(site$Peptide[i], "[A-Z]\\(\\+")),1,1)
    site$'Amino acid'[i] <- paste(a,collapse=";")
  }
}
#sequence长度
for(i in 1:length(site$Peptide)){
  site$Length[i] <- nchar(str_replace_all(site$Peptide[i], str_c("(\\(\\+(([1-9]{1}\\d*)|(0{1}))(\\.\\d{2})\\))"), ""))
}

ModifiedSite <- data.frame(Protein=Protein,Proteins = site$Accession,'Amino acid'=site$'Amino acid',
                           'Modified peptide'=site$Peptide,
                           'Position in peptide'=Position, 'Sequence length' = site$Length,
                           LFQ,stringsAsFactors=FALSE,check.names=F)
#整理，去掉没有修饰的肽段，分离修饰位点到不同行

if (grepl("pho", type)){
  ModifiedSite <- ModifiedSite[-which(is.na(ModifiedSite$`Position in peptide`)),] 
  ModifiedSite_new <- as.data.frame(matrix(nrow = 0,ncol = ncol(ModifiedSite)))
  colnames(ModifiedSite_new) = colnames(ModifiedSite)
  for(i in 1:nrow(ModifiedSite)){
    position <- unlist(str_split(ModifiedSite$`Position in peptide`[i],";"))
    if (length(position) == 1){
      ModifiedSite_new <- rbind(ModifiedSite_new,ModifiedSite[i,])
    }else{
      modisite <- as.data.frame(matrix(nrow=0,ncol=ncol(ModifiedSite)))
      colnames(modisite) = colnames(ModifiedSite)
      for(j in 1:length(position)){
        modisite <- rbind(modisite ,ModifiedSite[i,])
      }
      aa <- str_replace_all(ModifiedSite$`Amino acid`[i], "\\;[ACMDEFGHIKLNPQRV]", "")  %>% str_replace_all("[ACMDEFGHIKLNPQRV]\\;", "") #%>% str_replace_all(";M", "") %>% str_replace_all("M;", "")%>% str_replace_all(";A", "") %>% str_replace_all("A;", "")%>% str_replace_all(";D", "") %>% str_replace_all("D;", "")%>% str_replace_all(";F", "") %>% str_replace_all("F;", "")%>% str_replace_all(";G", "") %>% str_replace_all("G;", "")%>% str_replace_all(";I", "") %>% str_replace_all("I;", "")
      modisite$`Amino acid` <- unlist(str_split(aa, ";"))
      modisite$`Position in peptide` <- position
      ModifiedSite_new <- rbind(ModifiedSite_new,modisite)
    }
  }
  #ModifiedSite_new <- ModifiedSite_new[- which(is.na(ModifiedSite_new$Protein)), ]
  #ModifiedSite_new <- ModifiedSite_new[- grep("#", ModifiedSite_new$Proteins),]
}
if (type == "ace"){
  ModifiedSite <- ModifiedSite[-which(is.na(ModifiedSite$`Position in peptide`)),] 
  ModifiedSite_new <- as.data.frame(matrix(nrow = 0,ncol = ncol(ModifiedSite)))
  colnames(ModifiedSite_new) = colnames(ModifiedSite)
  for(i in 1:nrow(ModifiedSite)){
    position <- unlist(str_split(ModifiedSite$`Position in peptide`[i],";"))
    if (length(position) == 1){
      ModifiedSite_new <- rbind(ModifiedSite_new,ModifiedSite[i,])
    }else{
      modisite <- as.data.frame(matrix(nrow=0,ncol=ncol(ModifiedSite)))
      colnames(modisite) = colnames(ModifiedSite)
      for(j in 1:length(position)){
        modisite <- rbind(modisite ,ModifiedSite[i,])
      }
      aa <- str_replace_all(ModifiedSite$`Amino acid`[i], ";C", "") %>% str_replace_all("C;", "") #%>% str_replace_all(";M", "") %>% str_replace_all("M;", "")
      modisite$`Amino acid` <- unlist(str_split(aa, ";"))
      modisite$`Position in peptide` <- position
      ModifiedSite_new <- rbind(ModifiedSite_new,modisite)
    }
  }
  
  #ModifiedSite_new$`Amino acid` <- "K"
  ModifiedSite_new$Protein <- str_replace_all(ModifiedSite_new$Protein, "-.*$", "")
  #ModifiedSite_new <- ModifiedSite_new[-which(is.na(ModifiedSite_new$Protein)), ]
  ModifiedSite_new$`Amino acid` <- str_replace_all(ModifiedSite_new$`Amino acid`, ";C", "") %>% str_replace_all("C;", "")# %>% str_replace_all(";M", "") %>% str_replace_all("M;", "")
  #ModifiedSite_new <- ModifiedSite_new[-grep("#", ModifiedSite_new$Protein),]
}
if (type == "gly"){
  ModifiedSite <- ModifiedSite[-which(is.na(ModifiedSite$`Position in peptide`)),] 
  ModifiedSite_new <- as.data.frame(matrix(nrow = 0,ncol = ncol(ModifiedSite)))
  colnames(ModifiedSite_new) = colnames(ModifiedSite)
  for(i in 1:nrow(ModifiedSite)){
    position <- unlist(str_split(ModifiedSite$`Position in peptide`[i],";"))
    if (length(position) == 1){
      ModifiedSite_new <- rbind(ModifiedSite_new,ModifiedSite[i,])
    }else{
      modisite <- as.data.frame(matrix(nrow=0,ncol=ncol(ModifiedSite)))
      colnames(modisite) = colnames(ModifiedSite)
      for(j in 1:length(position)){
        modisite <- rbind(modisite ,ModifiedSite[i,])
      }
      modisite$`Position in peptide` <- position
      ModifiedSite_new <- rbind(ModifiedSite_new,modisite)
    }
  }
  ModifiedSite_new$`Amino acid` <- "K"
  ModifiedSite_new$Protein <- str_replace_all(ModifiedSite_new$Protein, "-.*$", "")
  #ModifiedSite_new <- ModifiedSite_new[-which(is.na(ModifiedSite_new$Protein)), ]
  #ModifiedSite_new <- ModifiedSite_new[-grep("#", ModifiedSite_new$Protein),]
}
if (type == "suc"){
  ModifiedSite <- ModifiedSite[-which(is.na(ModifiedSite$`Position in peptide`)),] 
  ModifiedSite_new <- as.data.frame(matrix(nrow = 0,ncol = ncol(ModifiedSite)))
  colnames(ModifiedSite_new) = colnames(ModifiedSite)
  for(i in 1:nrow(ModifiedSite)){
    position <- unlist(str_split(ModifiedSite$`Position in peptide`[i],";"))
    if (length(position) == 1){
      ModifiedSite_new <- rbind(ModifiedSite_new,ModifiedSite[i,])
    }else{
      modisite <- as.data.frame(matrix(nrow=0,ncol=ncol(ModifiedSite)))
      colnames(modisite) = colnames(ModifiedSite)
      for(j in 1:length(position)){
        modisite <- rbind(modisite ,ModifiedSite[i,])
      }
      modisite$`Position in peptide` <- position
      ModifiedSite_new <- rbind(ModifiedSite_new,modisite)
    }
  }
  #ModifiedSite_new$`Amino acid` <- "K"
  ModifiedSite_new$Protein <- str_replace_all(ModifiedSite_new$Protein, "-.*$", "")
  ModifiedSite_new$`Amino acid` <- str_replace_all(ModifiedSite_new$`Amino acid`, "\\;[ACMDLGRST]", "") %>% str_replace_all("[ACMDLGRST]\\;", "") #%>% str_replace_all(";M", "") %>% str_replace_all("M;", "") %>% str_replace_all("A;", "") %>% str_replace_all(";A", "")
  #ModifiedSite_new <- ModifiedSite_new[-which(is.na(ModifiedSite_new$Protein)), ]
  #ModifiedSite_new <- ModifiedSite_new[- grep("#", ModifiedSite_new$Proteins),]
}
if (type == "dea"){
  ModifiedSite <- ModifiedSite[-which(is.na(ModifiedSite$`Position in peptide`)),] 
  ModifiedSite_new <- as.data.frame(matrix(nrow = 0,ncol = ncol(ModifiedSite)))
  colnames(ModifiedSite_new) = colnames(ModifiedSite)
  for(i in 1:nrow(ModifiedSite)){
    position <- unlist(str_split(ModifiedSite$`Position in peptide`[i],";"))
    if (length(position) == 1){
      ModifiedSite_new <- rbind(ModifiedSite_new,ModifiedSite[i,])
    }else{
      modisite <- as.data.frame(matrix(nrow=0,ncol=ncol(ModifiedSite)))
      colnames(modisite) = colnames(ModifiedSite)
      for(j in 1:length(position)){
        modisite <- rbind(modisite ,ModifiedSite[i,])
      }
      aa <- str_replace_all(ModifiedSite$`Amino acid`[i], "\\;[ACMD]", "") %>% str_replace_all("[ACMD]\\;", "") #%>% str_replace_all(";M", "") %>% str_replace_all("M;", "")
      modisite$`Amino acid` <- unlist(str_split(aa, ";"))
      modisite$`Position in peptide` <- position
      ModifiedSite_new <- rbind(ModifiedSite_new,modisite)
    }
  }
  #ModifiedSite_new$`Amino acid` <- "K"
  ModifiedSite_new$Protein <- str_replace_all(ModifiedSite_new$Protein, "-.*$", "")
  #ModifiedSite_new <- ModifiedSite_new[-which(is.na(ModifiedSite_new$Protein)), ]
  ModifiedSite_new$`Amino acid` <- str_replace_all(ModifiedSite$`Amino acid`[i], "\\;[ACMD]", "") %>% str_replace_all("[ACMD]\\;", "") # %>% str_replace_all(";M", "") %>% str_replace_all("M;", "")
  #ModifiedSite_new <- ModifiedSite_new[-grep("#", ModifiedSite_new$Protein),]
}

if (type == "mal"){
  ModifiedSite <- ModifiedSite[-which(is.na(ModifiedSite$`Position in peptide`)),] 
  ModifiedSite_new <- as.data.frame(matrix(nrow = 0,ncol = ncol(ModifiedSite)))
  colnames(ModifiedSite_new) = colnames(ModifiedSite)
  for(i in 1:nrow(ModifiedSite)){
    position <- unlist(str_split(ModifiedSite$`Position in peptide`[i],";"))
    if (length(position) == 1){
      ModifiedSite_new <- rbind(ModifiedSite_new,ModifiedSite[i,])
    }else{
      modisite <- as.data.frame(matrix(nrow=0,ncol=ncol(ModifiedSite)))
      colnames(modisite) = colnames(ModifiedSite)
      for(j in 1:length(position)){
        modisite <- rbind(modisite ,ModifiedSite[i,])
      }
      modisite$`Position in peptide` <- position
      ModifiedSite_new <- rbind(ModifiedSite_new,modisite)
    }
  }
  ModifiedSite_new$`Amino acid` <- "K"
  
  #ModifiedSite_new <- ModifiedSite_new[-which(is.na(ModifiedSite_new$Protein)), ]
  #ModifiedSite_new <- ModifiedSite_new[-grep("#", ModifiedSite_new$Protein),]
}
if (type == "oglc"){
  ModifiedSite <- ModifiedSite[-which(is.na(ModifiedSite$`Position in peptide`)),] 
  ModifiedSite_new <- as.data.frame(matrix(nrow = 0,ncol = ncol(ModifiedSite)))
  colnames(ModifiedSite_new) = colnames(ModifiedSite)
  for(i in 1:nrow(ModifiedSite)){
    position <- unlist(str_split(ModifiedSite$`Position in peptide`[i],";"))
    if (length(position) == 1){
      ModifiedSite_new <- rbind(ModifiedSite_new,ModifiedSite[i,])
    }else{
      modisite <- as.data.frame(matrix(nrow=0,ncol=ncol(ModifiedSite)))
      colnames(modisite) = colnames(ModifiedSite)
      for(j in 1:length(position)){
        modisite <- rbind(modisite ,ModifiedSite[i,])
      }
      aa <- str_replace_all(ModifiedSite$`Amino acid`[i], ";C", "") %>% str_replace_all("C;", "") %>% str_replace_all(";M", "") %>% str_replace_all("M;", "")
      modisite$`Amino acid` <- unlist(str_split(aa, ";"))
      modisite$`Position in peptide` <- position
      ModifiedSite_new <- rbind(ModifiedSite_new,modisite)
    }
  }
  ModifiedSite_new$Protein <- str_replace_all(ModifiedSite_new$Protein, "-.*$", "")
  #ModifiedSite_new <- ModifiedSite_new[-which(is.na(ModifiedSite_new$Protein)), ]
  ModifiedSite_new$`Amino acid` <- str_replace_all(ModifiedSite_new$`Amino acid`, ";C", "") %>% str_replace_all("C;", "") %>% str_replace_all(";M", "") %>% str_replace_all("M;", "")
}
if (type == "dim"){
  ModifiedSite <- ModifiedSite[-which(is.na(ModifiedSite$`Position in peptide`)),] 
  ModifiedSite_new <- as.data.frame(matrix(nrow = 0,ncol = ncol(ModifiedSite)))
  colnames(ModifiedSite_new) = colnames(ModifiedSite)
  for(i in 1:nrow(ModifiedSite)){
    position <- unlist(str_split(ModifiedSite$`Position in peptide`[i],";"))
    if (length(position) == 1){
      ModifiedSite_new <- rbind(ModifiedSite_new,ModifiedSite[i,])
    }else{
      modisite <- as.data.frame(matrix(nrow=0,ncol=ncol(ModifiedSite)))
      colnames(modisite) = colnames(ModifiedSite)
      for(j in 1:length(position)){
        modisite <- rbind(modisite ,ModifiedSite[i,])
      }
      aa <- str_replace_all(ModifiedSite$`Amino acid`[i], "\\;[ACMDEFGHIKLNPQRV]", "")  %>% str_replace_all("[ACMDEFGHIKLNPQRV]\\;", "") #%>% str_replace_all(";M", "") %>% str_replace_all("M;", "")%>% str_replace_all(";A", "") %>% str_replace_all("A;", "")%>% str_replace_all(";D", "") %>% str_replace_all("D;", "")%>% str_replace_all(";F", "") %>% str_replace_all("F;", "")%>% str_replace_all(";G", "") %>% str_replace_all("G;", "")%>% str_replace_all(";I", "") %>% str_replace_all("I;", "")
      modisite$`Amino acid` <- unlist(str_split(aa, ";"))
      modisite$`Position in peptide` <- position
      ModifiedSite_new <- rbind(ModifiedSite_new,modisite)
    }
  }
  
  #ModifiedSite_new$`Amino acid` <- "K"
  ModifiedSite_new$`Amino acid` <- str_replace_all(ModifiedSite_new$`Amino acid`[i], "\\;[ACMDEFGHIKLNPQRV]", "")  %>% str_replace_all("[ACMDEFGHIKLNPQRV]\\;", "") 
  ModifiedSite_new$Protein <- str_replace_all(ModifiedSite_new$Protein, "-.*$", "")
  #ModifiedSite_new <- ModifiedSite_new[-grep("#", ModifiedSite_new$Protein),]
  #ModifiedSite_new <- ModifiedSite_new[-which(is.na(ModifiedSite_new$Protein)), ]
}
if (type == "mme"){
  ModifiedSite <- ModifiedSite[-which(is.na(ModifiedSite$`Position in peptide`)),] 
  ModifiedSite_new <- as.data.frame(matrix(nrow = 0,ncol = ncol(ModifiedSite)))
  colnames(ModifiedSite_new) = colnames(ModifiedSite)
  for(i in 1:nrow(ModifiedSite)){
    position <- unlist(str_split(ModifiedSite$`Position in peptide`[i],";"))
    if (length(position) == 1){
      ModifiedSite_new <- rbind(ModifiedSite_new,ModifiedSite[i,])
    }else{
      modisite <- as.data.frame(matrix(nrow=0,ncol=ncol(ModifiedSite)))
      colnames(modisite) = colnames(ModifiedSite)
      for(j in 1:length(position)){
        modisite <- rbind(modisite ,ModifiedSite[i,])
      }
      modisite$`Position in peptide` <- position
      ModifiedSite_new <- rbind(ModifiedSite_new,modisite)
    }
  }
  ModifiedSite_new$`Amino acid` <- "R"
  ModifiedSite_new$Protein <- str_replace_all(ModifiedSite_new$Protein, "-.*$", "")
}
if (type == "mdt"){
  ModifiedSite <- ModifiedSite[-which(is.na(ModifiedSite$`Position in peptide`)),] 
  ModifiedSite_new <- as.data.frame(matrix(nrow = 0,ncol = ncol(ModifiedSite)))
  colnames(ModifiedSite_new) = colnames(ModifiedSite)
  for(i in 1:nrow(ModifiedSite)){
    position <- unlist(str_split(ModifiedSite$`Position in peptide`[i],";"))
    if (length(position) == 1){
      ModifiedSite_new <- rbind(ModifiedSite_new,ModifiedSite[i,])
    }else{
      modisite <- as.data.frame(matrix(nrow=0,ncol=ncol(ModifiedSite)))
      colnames(modisite) = colnames(ModifiedSite)
      for(j in 1:length(position)){
        modisite <- rbind(modisite ,ModifiedSite[i,])
      }
      aa <- str_replace_all(ModifiedSite$`Amino acid`[i], "\\;[ACDGSYHW]", "") %>% str_replace_all("[ACDGSYHW]\\;", "")
      modisite$`Amino acid` <- unlist(str_split(aa, ";"))
      modisite$`Position in peptide` <- position
      ModifiedSite_new <- rbind(ModifiedSite_new,modisite)
    }
  }
  ModifiedSite_new$`Amino acid` <- str_replace_all(ModifiedSite_new$`Amino acid`, "\\;[ACDGSYHW]", "") %>% str_replace_all("[ACDGSYHW]\\;", "")
  ModifiedSite_new$Protein <- str_replace_all(ModifiedSite_new$Protein, "-.*$", "")
}
if(length(which(is.na(ModifiedSite_new$Protein))) >0){
  ModifiedSite_new <- ModifiedSite_new[- which(is.na(ModifiedSite_new$Protein)), ]
}
if(length(grep("#", ModifiedSite_new$Proteins)) >0){
  ModifiedSite_new <- ModifiedSite_new[- grep("#", ModifiedSite_new$Proteins),]
}
#ModifiedSite_new <- ModifiedSite_new[-grep("#", ModifiedSite_new$Protein),]
                           #Position=Position, 
                           #Charge=site$Charge,
                           #Contaminant=Contaminant,Reverse=Reverse,
                           #'Positions within Proteins'=site$'Positions within proteins','Fasta headers'=site$'Fasta headers',
                           #'Leading proteins'=LeadingProteins,'Positions within Leading proteins'=site$Positions,
                           #'Sequence window'=site$'Sequence window',
                           #Score=site$Score,'Score for localization'=site$'Score for localization',
                           #'Score diffs'=site[,c(grep("Score diffs$",colnames(site),fixed=FALSE))],
                           #'Mass error [ppm]'=site$`Mass error [ppm]`,
             

#colnames(ModifiedSite)[4] <- paste0(sub("Sites.txt","",filename), c(" Probabilities", " Score diffs"))
# ModifiedSite <- subset( ModifiedSite,Reverse != "+" & Contaminant!= "+")[,-(2:3)]
# if(TRUE %in% grepl("(^CON)|(^REV)",ModifiedSite$Protein))
#   ModifiedSite <- ModifiedSite[-grep("(^CON)|(^REV)",ModifiedSite$Protein),]
# if(TRUE %in% grepl("(^CON)|(^REV)",ModifiedSite$'Leading proteins'))
#   ModifiedSite <- ModifiedSite[-grep("(^CON)|(^REV)",ModifiedSite$'Leading proteins'),]

# **************************************************************************************************************************************************** 
# 合并位点表和蛋白表
# **************************************************************************************************************************************************** 
#ModifiedSite_new <- ModifiedSite 
#uniprot数据库进行查库增加蛋白名称和基因名
# protein_name <- c()
# genename<-c()
# func <- c()
# if(database == "uniprot"){
#   for (i in 1:length(ModifiedSite_new$"Fasta headers")) {
#     F1 <- substr(ModifiedSite_new$"Fasta headers"[i],regexpr(".+?PE=",ModifiedSite_new$"Fasta headers"[i],perl = TRUE),attr(regexpr(".+?PE=",ModifiedSite_new$"Fasta headers"[i],perl = TRUE),"match.length"))
#     Fnum<-regexpr(" .+ OS=",F1,perl = TRUE)
#     protein_name <- c(protein_name,substr(F1,Fnum+1,Fnum+attr(Fnum,"match.length")-5))
#     if(grepl("GN=",F1,fixed = TRUE)){
#       d<-regexpr("GN=.+ PE=",F1,perl = TRUE)
#       genename<-c(genename,substr(F1,d+3,d+attr(d,"match.length")-5))
#     }else{
#       genename<-c(genename,"")
#     }
#   }
#   #提取function
#   myfuntions <- data.frame(Protein = "uniprotid", func = "function", stringsAsFactors = F)
#   con <- dbConnect(SQLite(), "/database/uniprot/uniprot.db")
#   for (p in ModifiedSite_new[!duplicated(ModifiedSite_new[,1]),1]) {
#     res <- dbSendQuery(con, paste0("SELECT * FROM uniprot WHERE Entry='", p, "'"))
#     a <- dbFetch(res)
#     dbClearResult(res)
#     if(nrow(a) == 0){
#       oneresult <- data.frame(Protein = p, func = "", stringsAsFactors = F)
#     }else{
#       oneresult <- data.frame(Protein = p, func = a$Function, stringsAsFactors = F)
#     }
#     myfuntions <- rbind(myfuntions,oneresult)
#   }
#   dbDisconnect(con)
#   myfuntions <- myfuntions[-1,]
#   rownames(myfuntions) <- myfuntions[,1]
#   nname <- c("Protein","Protein Name","Gene Name","Function",colnames(ModifiedSite_new)[2:ncol(ModifiedSite_new)])
#   ModifiedSite_new <- data.frame(ModifiedSite_new[,1],protein_name,genename,myfuntions[ModifiedSite_new[,1],2],ModifiedSite_new[,2:ncol(ModifiedSite_new)],stringsAsFactors=FALSE,check.names=F)
#   colnames(ModifiedSite_new)<-nname
# }else if(database == "e"){
#   for (i in 1:length(ModifiedSite_new$"Fasta headers")) {
#     if(grepl("description:",ModifiedSite_new$"Fasta headers"[i],fixed = TRUE)){
#       Fnum<-regexpr("description:.+",ModifiedSite_new$"Fasta headers"[i],perl = TRUE)
#       protein_name <- c(protein_name, sub(" \\[.+$","",substr(ModifiedSite_new$"Fasta headers"[i],Fnum+12, Fnum+attr(Fnum,"match.length")),perl=TRUE))
#       if(grepl("gene_symbol:",ModifiedSite_new$"Fasta headers"[i],fixed = TRUE)){
#         d<-regexpr("gene_symbol:.+? description",ModifiedSite_new$"Fasta headers"[i],perl = TRUE)
#         dme <- substr(ModifiedSite_new$"Fasta headers"[i],d+12, d+attr(d,"match.length"))
#         genename<-c(genename,sub(" description:","",dme,perl=TRUE))
#       }else{
#         genename<-c(genename,"")
#       }
#     }else{
#       protein_name <- c(protein_name, "")
#       if(grepl("gene_symbol:",ModifiedSite_new$"Fasta headers"[i],fixed = TRUE)){
#         d<-regexpr("gene_symbol:.+",ModifiedSite_new$"Fasta headers"[i],perl = TRUE)
#         genename<-c(genename, sub(";.+$","",substr(ModifiedSite_new$"Fasta headers"[i],d+12, d+attr(d,"match.length")),perl=TRUE))
#       }else{
#         genename<-c(genename,"")
#       }
#     }
#   }
#   nname <- c(colnames(ModifiedSite_new)[1],"Protein Name","Gene Name",colnames(ModifiedSite_new)[2:ncol(ModifiedSite_new)])
#   ModifiedSite_new <- data.frame(apply(ModifiedSite_new, 1, function(x){return(strsplit(x[1],"\\.")[[1]][1])}),protein_name,genename,ModifiedSite_new[,2:ncol(ModifiedSite_new)],stringsAsFactors=FALSE,check.names=F)
#   colnames(ModifiedSite_new)<-nname
# }
####################肽段蛋白对应##########################
Proteins <- read.table("db.protein-peptides.csv", header = TRUE, sep = ",", check.names = F, comment.char = "*")
#ProScore <- read.table("db.protein-peptides.csv", header = TRUE, sep = ",", check.names = F, comment.char = "*")
MW <- Proteins$Mass
Score <- Proteins$`-10LgP`
MassError <- Proteins$ppm

Proteins$Peptide <- str_replace_all(Proteins$Peptide, "^[A-Z]\\.", "") %>% str_replace_all("\\.[A-Z]$", "")
Proteins$Accession <- str_replace_all(Proteins$Accession, "\\|.*$", "") %>% str_replace_all("-.*$", "")
Propep <- unique(Proteins[, c(2,4,6,7,9,ncol(Proteins)-5, ncol(Proteins)-4,ncol(Proteins)-2)])#unique(Proteins[, c(4,ncol(Proteins)-5,ncol(Proteins)-4,2)])

Motifsite <- left_join(ModifiedSite_new, Propep, by = c("Modified peptide" = "Peptide", "Protein" = "Accession"))

########lfq表中蛋白肽段不对应的，使用db.protein-peptides对应正确的关系########
if(length(which(is.na(Motifsite$Start))) >0){
  Motifsiteadd <- Motifsite[which(is.na(Motifsite$Start)), ]
  Motifsiteadd <- Motifsiteadd[, 1:(ncol(Motifsiteadd)-6)]
  Motifsite <- Motifsite[-which(is.na(Motifsite$Start)), ]
  Motifsiteadd1 <- Motifsiteadd[0,]
  for(m in 1:nrow(Motifsiteadd)){
    Propepi <- Propep[Propep$Peptide %in% Motifsiteadd$`Modified peptide`[m], ]
    if(nrow(Propepi) >0){
      Motifsiteadd3 <- data.frame(Protein = Propepi$Accession,Motifsiteadd[m,2:ncol(Motifsiteadd)], check.names = FALSE)
      Motifsiteadd1 <- rbind(Motifsiteadd1,Motifsiteadd3)       
    }else{
      next
    }
  }
  Motifsiteadd1 <- unique(Motifsiteadd1)
  Motifsiteadd <- left_join(Motifsiteadd1, Propep, by = c("Modified peptide" = "Peptide", "Protein" = "Accession"))
  Motifsite <- rbind(Motifsite,Motifsiteadd)
}
Motifsite$PTMLocation <- paste0(Motifsite$`Amino acid`, as.numeric(Motifsite$Start)+as.numeric(Motifsite$`Position in peptide`)-1)

######################蛋白信息############################
Proinfo <- read.table("db.proteins.csv", header = TRUE, sep = ",", check.names = F, comment.char = "*")

Proinfo <- Proinfo[, c(3,ncol(Proinfo))]
Proinfo$Accession <- str_replace_all(Proinfo$Accession,"\\|.*$","")
ModifiedSite_new <- left_join(Motifsite, Proinfo, by = c("Protein" = "Accession"))
protein_name <- c()
genename<-c()
if(database == "uniprot"){
  for (i in 1:length(ModifiedSite_new$Description)) {
    a<-as.character(ModifiedSite_new$Description[i])
    pnum <- regexpr(".+?PE=",a,perl = TRUE)
    F1 <- substr(a,pnum,attr(pnum,"match.length"))
    Fnum<-regexpr(" .+ OS=",F1,perl = TRUE)
    F2 <- str_replace_all(a, " OS=.*$", "")
    protein_name <- c(protein_name,F2)
    if(grepl("GN=",F1,fixed = TRUE)){
      d<-regexpr("GN=.+ PE=",F1,perl = TRUE)
      genename<-c(genename,substr(F1,d+3,d+attr(d,"match.length")-5))
    }else{
      genename<-c(genename,"")
    }
  }
}else if(database == "e"){
  for (i in 1:length(ModifiedSite_new$Description)) {
    a<-as.character(ModifiedSite_new$Description[i])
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
      genename<-c(genename,"")
    }
  }
}
ModifiedSite_new$"Protein Name" <- protein_name
ModifiedSite_new$"Gene Name" <- genename

ModifiedPro <- ModifiedSite_new$Protein
ModifiedPep <- gsub("\\(.*?\\)","",ModifiedSite_new[,c(grep("Modified peptide",colnames(ModifiedSite_new),fixed=FALSE))],perl=TRUE)
ModifiedPos <- paste(rownames(ModifiedSite_new),ModifiedSite_new$Protein,ModifiedSite_new$`Position in peptide`,sep=":")
Site <-data.frame(Protein=ModifiedSite_new$Protein,Position=ModifiedPos,Type=ModifiedSite_new$'Amino acid',stringsAsFactors=FALSE)

#生成总的motif的文件
motif_path <- createdir(paste0(getwd(),"/motif"))

#先处理fasta文件
faDB <- readAAStringSet("tmp.fasta",format = "fasta")
#faDB<-read.fasta(file = "tmp.fasta", seqtype = "AA",as.string = TRUE)

getMotifSeq <- function(x){
  proid <- x[1] %>% as.character()
  site <- x[2]
  tryCatch({seq <- faDB[proid] %>% as.character()
  seq <- faDB[proid] %>% as.character()
  site <- str_split(site,",")[[1]] #%>% str_extract_all("\\d+") %>% unlist() %>% as.numeric()
  mseqs <- c()
  for (i in site) {
    if(is.na(i)|i==""){
      return(NA)
    }else{
      aa <- str_extract(i,"[A-Z]")
      pos <- str_extract(i,"\\d+") %>% as.numeric()
      if(pos<7){
        seqtmp <- str_sub(seq,end = pos+6)
        mseq <- str_c(str_c(rep("_",13-str_length(seqtmp)),collapse = ""),seqtmp)
      }else if(pos > (str_length(seq)-6)){
        seqtmp <- str_sub(seq,pos-6)
        mseq <- str_c(seqtmp,str_c(rep("_",13-str_length(seqtmp)),collapse = ""))
      }else{
        mseq <- str_sub(seq,pos-6,pos+6)
      }
      mseqs <- c(mseqs,mseq)
    }
  }
  return(str_c(mseqs,collapse = ";"))},error=function(e){return(NA)})
}

ModifiedSite_new$MotifSequence <- apply(ModifiedSite_new[,c("Protein","PTMLocation")],1,getMotifSeq)
##############loop################
#  for(i in 1:nrow(Motifsite)){
#    getMotifSeq(ModifiedSite_new[,c("Protein","PTMLocation")][i,])
#  }
motifall <- ModifiedSite_new$MotifSequence %>%  unlist() %>% unique()
motifall <- motifall[!is.na(motifall)]
# wb<-createWorkbook()
# setwidths <- c(rep(10,fixlength),rep(12,ncol(ModifiedSite_new)-fixlength))
# creatsheets(wb,"sheet1",setwidths,nrow(ModifiedSite_new),ncol(ModifiedSite_new))
# addStyle(wb,"sheet1",createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
# addStyle(wb,"sheet1",createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):(ncol(ModifiedSite_new) - 1), gridExpand = TRUE,stack=TRUE)
# addStyle(wb,"sheet1",createStyle(fgFill = "#528B8B"), rows = 1, cols = ncol(ModifiedSite_new), gridExpand = TRUE,stack=TRUE)
# addStyle(wb, "sheet1", createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(ModifiedSite_new), gridExpand = TRUE,stack=TRUE)
# writeData(wb, sheet="sheet1",ModifiedSite_new, colNames=TRUE,rowNames=FALSE)
# saveWorkbook(wb,paste(path_excel,"附件1_修饰肽段motif列表.xlsx",sep=""),overwrite =TRUE)
# write.table(ModifiedSite_new[!duplicated(ModifiedSite_new[,2]),2],"all_list.txt",row.names=F,col.names=F,quote=F)
write.table(motifall,file = str_c(motif_path,"/motif.txt"),col.names = FALSE,row.names = FALSE,quote = F) 
if(database == "n"){
  ModifiedSite_new1 <- ModifiedSite_new[, c(1:6,ncol(ModifiedSite_new)-1,(ncol(ModifiedSite_new)-8):(ncol(ModifiedSite_new)-2),ncol(ModifiedSite_new), 7:(7+nrow(samples)-1))]
}else{
  ModifiedSite_new1 <- ModifiedSite_new[, c(1:6,(ncol(ModifiedSite_new)-3):(ncol(ModifiedSite_new)-1),(ncol(ModifiedSite_new)-10):(ncol(ModifiedSite_new)-4), ncol(ModifiedSite_new), 7:(7+nrow(samples)-1))]
}
#将定量值之前的长度写入文本文件中，以便进行后续 概述_修饰肽段鉴定与定量总览.xlsx中鉴定总览的sheet的标色
fixlength <- ncol(ModifiedSite_new1)-ncol(LFQ)
write.table(fixlength,"fixlength.txt",row.names=F,col.names=F,quote=F)

#获取定量值
LFQ <-  as.data.frame(ModifiedSite_new1[,grep("Intensity",colnames(ModifiedSite_new1),fixed=F)])
colnames(LFQ) <- colnames(ModifiedSite_new1)[grep("Intensity ",colnames(ModifiedSite_new1),fixed=FALSE)]
#是否进行中位数校正
if(median_val){
  LFQ <- log2(LFQ)
  Median <- apply(LFQ,2,median,na.rm=TRUE)
  for(i in 1:nrow(LFQ)){
    for(j in 1:ncol(LFQ)){
      LFQ[i,j] <- 2^(LFQ[i,j]/Median[j]*mean(Median,na.rm=TRUE))
    }
  }
  ModifiedSite_new1 <- data.frame(ModifiedSite_new1[,1:fixlength],LFQ,stringsAsFactors=FALSE,check.names=F)
}
#if(median_val2){
#LFQ <- log2(LFQ)
#  total.sum <- apply(LFQ, 1, sum, na.rm=TRUE)
#  LFQ <- LFQ/total.sum
#  Median <- apply(LFQ,2,median,na.rm=TRUE)
#  for (i in 1:ncol(LFQ)) {
#    LFQ[,i] <- LFQ[,i]/Median[i]
#  }
#  ModifiedSite_new <- data.frame(ModifiedSite_new[,1:fixlength],LFQ,stringsAsFactors=FALSE,check.names=F)
#}
#计算样品间相关系数
corLFQ<-log2(na.omit(LFQ))
corsamples<-cor(corLFQ,use = "everything",method = "pearson")
colnames(corsamples)<-sub("Intensity ","",colnames(corsamples))
rownames(corsamples)<-sub("Intensity ","",rownames(corsamples))
write.csv(corsamples,file = "样品间相关系数.csv",row.names=TRUE,quote = FALSE)

#字符太大无法写入excel单元格的处理,截取32000个字符写入单元格，如果有太长会输出txt文件
longstr<-FALSE
ModifiedSite_new_longstr<-ModifiedSite_new1
for(i in 1:nrow(ModifiedSite_new1)){
  for(j in 2:7){
    if(ifelse(is.na(ModifiedSite_new1[i,j]),0,nchar(as.character(ModifiedSite_new1[i,j])))>=32000){
      ModifiedSite_new1[i,j]<-substr(as.character(ModifiedSite_new1[i,j]),1,32000)
      longstr<-TRUE
    }
  }
}
if(longstr)
  write.table(ModifiedSite_new_longstr,"附件1_修饰肽段鉴定列表.txt",row.names=FALSE,col.names=TRUE,sep="\t")

#各个样品组
group <- levels(as.factor(samples[,3]))

#在附件1中添加是不是定量还是定性的
#判断每个样品组大于一半通道有值算为定量到的(去并集后),得到一个定量到的修饰位点，修饰肽段，修饰蛋白的data.frame
has_value <- c() #筛选有值的
for (i in 1:length(group)) {
  LFQ_g <- LFQ[,paste0("Intensity ",samples[which(samples[,3] == group[i]),2])]
  if(!is.data.frame(LFQ_g))
    LFQ_g <- as.data.frame(LFQ_g)
  flag <- which(apply(LFQ_g, 1, function(x){ifelse(sum(!is.na(x))>(length(x)/2),TRUE,FALSE)})==TRUE)
  has_value <- union(has_value,flag)
}
ModifiedSite_new1$"Identified or Quantified peptide" <- rep(NA, nrow(ModifiedSite_new1))
for(i in 1:nrow(ModifiedSite_new1)){
  ModifiedSite_new1$"Identified or Quantified peptide"[i] <- ifelse(i %in% has_value, "Quantified", "Identified")
}
if(database == "e"){
  ModifiedSite_new1$Protein <-apply(ModifiedSite_new1, 1, function(x){return(strsplit(x[1],"\\.")[[1]][1])})
}
wb<-createWorkbook()
setwidths <- c(rep(10,fixlength),rep(12,ncol(ModifiedSite_new1)-fixlength))
creatsheets(wb,"sheet1",setwidths,nrow(ModifiedSite_new1),ncol(ModifiedSite_new1))
addStyle(wb,"sheet1",createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
addStyle(wb,"sheet1",createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):(ncol(ModifiedSite_new1) - 1), gridExpand = TRUE,stack=TRUE)
addStyle(wb,"sheet1",createStyle(fgFill = "#528B8B"), rows = 1, cols = ncol(ModifiedSite_new1), gridExpand = TRUE,stack=TRUE)
addStyle(wb, "sheet1", createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(ModifiedSite_new1), gridExpand = TRUE,stack=TRUE)
writeData(wb, sheet="sheet1",ModifiedSite_new1,colNames=TRUE,rowNames=FALSE)
saveWorkbook(wb,paste(path_excel,"附件1_修饰肽段鉴定列表.xlsx",sep=""),overwrite =TRUE)
write.table(ModifiedSite_new1[!duplicated(ModifiedSite_new1[,1]),1],"all_list.txt",row.names=F,col.names=F,quote=F)

# ModifiedSite Distribution
# *****************************************************************************************************************
SiteStatisticPipe <- function(Siteset){
  SiteStatistic <- c()
  for (i in 1:length(levels(as.factor(Siteset$Protein)))){
    tmp <- subset(Siteset,Protein==levels(as.factor(Siteset$Protein))[i])
    SiteStatistic <-c( SiteStatistic,length(levels(as.factor(tmp[,2]))))
  }
  SiteStatistic <-cbind(levels(as.factor(Siteset$Protein)),SiteStatistic)
  colnames(SiteStatistic) <- c("Protein","ModifiedSite_Num")
  return(SiteStatistic)
}
SiteStatistic <- SiteStatisticPipe(Site)
write.table(SiteStatistic,paste0(path, ifelse(tolower(type)=="phospho","Phosphorylated", "Modification"), "Site_Statistic.csv"),row.names=FALSE,col.names=TRUE,sep=",")
#如果是磷酸化，包括修饰位点STY的统计其数目
if(type == 'pho'){
  SSite <- subset(Site,Type=="S")
  TSite <- subset(Site,Type=="T")
  YSite <- subset(Site,Type=="Y")
  SSiteStatistic <- SiteStatisticPipe(SSite)
  TSiteStatistic <- SiteStatisticPipe(TSite)
  YSiteStatistic <- SiteStatisticPipe(YSite)
  write.table(SSiteStatistic,paste(path,"PhosphorylatedSSite_Statistic.csv",sep=""),row.names=FALSE,col.names=TRUE,sep=",")
  write.table(TSiteStatistic,paste(path,"PhosphorylatedTSite_Statistic.csv",sep=""),row.names=FALSE,col.names=TRUE,sep=",")
  write.table(YSiteStatistic,paste(path,"PhosphorylatedYSite_Statistic.csv",sep=""),row.names=FALSE,col.names=TRUE,sep=",")
}

# 绘制每个蛋白内修饰位点分布图
# if(grepl("Phospho \\(Y\\)",filename)){
#other.type <- 'Modification'
# }else{
other.type <- ifelse(tolower(type) == 'pho', 'Phosphorylated', 'Modification')
# }
SiteStatistic <- SiteStatistic %>% (function(x){return(data.frame(Protein=x[,1],ModifiedSite_Num=as.numeric(x[,2]),stringsAsFactors = F))})
Frequency <- table(cut(SiteStatistic[,2],c(0:15,Inf)))
Lab <- round(sum(Frequency[-1])/sum(Frequency)*100,2) #>=2的位点蛋白的比例
plotdata <- data.frame(sitenum=c(1:16),Frequency,tname=rep(paste0(other.type, " Site Distribution"),16),stringsAsFactors = F) #形成绘图的data.frame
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
  annotate("text",x=12,y=max(Frequency)*0.92,label=paste(as.vector(SiteStatistic[which(SiteStatistic[,2]>=max(SiteStatistic[,2]))[1],1]),"=",max(SiteStatistic[,2])," sites",sep=""))
#绘制分布图
png(filename = paste(path, other.type, "SitesInPro.png",sep=""),width = 23,height = 12,units ="cm",bg="white",res=300)
p
dev.off()

# 绘制修饰位点频率分布图
tmp <- merge(x = SiteStatistic, y = ModifiedSite_new_longstr[,c("Protein","Sequence length")][!duplicated(ModifiedSite_new1[,1]),], by = "Protein",all.x = T)
Freq <- as.numeric(tmp[,2]) / as.numeric(tmp[,3]) * 100
maxaxis <- max(abs(ceiling(min(log2(Freq)))),ceiling(max(log2(Freq))))
png(filename = paste(path, other.type, "Frequency.png",sep = ""),width = 16,height = 12,units = "cm",bg = "white",res = 300)
par(mar=c(6,8,5,8)+0.1,font.lab = 1,cex.axis = 0.8,cex.lab = 1,font = 1,cex = 1)  
boxplot(log2(Freq),col = "#473C8B",width = 0.6,ylab = paste0("log2 ", other.type, " Frequency"),boxwex = 0.25,ylim = c(-maxaxis*1.5,maxaxis*1.4+2),yaxt = "n")
text(1,max(log2(Freq)*1.25,na.rm = TRUE),paste("Mean Frequency=",round(mean(Freq),2),"%",sep = ""))
rect(xleft = 0.462,ybottom = maxaxis*1.4,xright = 1.54,ytop = maxaxis*1.4+2.6,col = "grey",lwd = 2,border = "black")
text(1,maxaxis*1.4+1.3,paste0(other.type, " Site Frequency"))
axis(2,at = c(-maxaxis,0,maxaxis),label = c(-maxaxis,0,maxaxis))
dev.off()

# 统计修饰位点修饰肽段及修饰蛋白
#根据在附件1中添加是不是定量还是定性的has_value得到哪些是定量到的肽段，然后计算位点，肽段，蛋白的数目
Modified_quant <- ModifiedSite_new1[has_value,c("Protein","Position in peptide",colnames(ModifiedSite_new1)[grep("Modified peptide",colnames(ModifiedSite_new1),fixed=FALSE)])]
Modified_quant <- na.omit(Modified_quant)
Modified_quant[,3] <- gsub("\\(.*?\\)","",Modified_quant[,3],perl = TRUE)
Modified_quant[,2] <- paste(rownames(Modified_quant),Modified_quant[,1],Modified_quant[,2],sep=":")
#数目统计
Modified_num <- c(sum(!duplicated(ModifiedPos)),sum(!duplicated(ModifiedPep)),sum(!duplicated(ModifiedPro)))
Modified_quant_num <- c(sum(!duplicated(Modified_quant[,2])),sum(!duplicated(Modified_quant[,3])),sum(!duplicated(Modified_quant[,1])))
no_num <- Modified_num - Modified_quant_num
tonum <- c(no_num[1],Modified_quant_num[1],no_num[2],Modified_quant_num[2],no_num[3],Modified_quant_num[3])
Modified_result <- data.frame(type=c(rep(paste0(ifelse(tolower(type) == "mal","Malonyl",filename ),"sites"),2),rep(paste0(ifelse(tolower(type) == "mal","Malonyl",filename ),"peptides"),2),rep(paste0(ifelse(tolower(type) == "mal","Malonyl",filename ),"proteins"),2)),num=tonum,col=c("a","b","c","d","e","f"),
                              stringsAsFactors = F)
Modified_result$type <- factor(Modified_result$type,levels = Modified_result$type[c(5,3,1)])
write.table(data.frame(positionnum=c(Modified_num[1],Modified_quant_num[1]),peptidenum=c(Modified_num[2],Modified_quant_num[2]),
                       proteinnum=c(Modified_num[3],Modified_quant_num[3]),stringsAsFactors = F),file = paste0(path, ifelse((type == "pho"), "Phospho", "Modification"), "Statistic.csv"),
            sep = ',',col.names = T,row.names = F,quote = F)
#绘图
max.num <- ifelse((tonum[1]+tonum[2])>=(tonum[3]+tonum[4]),tonum[1]+tonum[2],tonum[3]+tonum[4])
if(tolower(type) == "ace"){
  start.positon <- 0.265
}else if(tolower(type) == "pho"){
  start.positon <- 0.3
}else if(tolower(type) == "tpho"){
  start.positon <- 0.3
}else if(tolower(type) == "suc"){
  start.positon <- 0.286
}else if(tolower(type) == "oglc"){
  start.positon <- 0.286
}else if(tolower(type) == "gly"){
  start.positon <- 0.27
}else if(tolower(type) == "dea"){
  start.positon <- 0.398
}else if(tolower(type) == "dim"){
  start.positon <- 0.295
}else if(tolower(type) == "mal"){
  start.positon <- 0.3
}else if(tolower(type) == "mme"){
  start.positon <- 0.3
}else if(tolower(type) == "mdt"){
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

png(filename = paste(path,ifelse((type == "pho"), "Phospho", "Modification"),"Statistic.png",sep=""),width = 12,height = 8,units ="cm",bg="white",res=300)
gp
dev.off()

if(type == "pho"){
  # 统计STY分布比例
  S <- round(sum(as.numeric(SSiteStatistic[,2]))/length(levels(as.factor( ModifiedPos)))*100,2)
  T <- round(sum(as.numeric(TSiteStatistic[,2]))/length(levels(as.factor( ModifiedPos)))*100,2)
  Y <- round(sum(as.numeric(YSiteStatistic[,2]))/length(levels(as.factor( ModifiedPos)))*100,2)
  Label <- paste(c("S","T","Y"),":",c(S,T,Y),"%",sep="")
  png(filename = paste(path,"Phospho_STY_Distribution.png",sep=""),width = 20,height = 18,units ="cm",bg="white",res=300)
  par(mar=c(4, 4, 3, 4)+0.1,font.lab=2,font.axis=1,cex.lab=0.8,cex.axis=0.8)
  pie(c(S,T,Y),labels=Label,col=c("#473C8B","#EE4000","#FFA500"),cex=1.5)
  dev.off()
}
ModifiedSiteAnnot <-rbind(paste(Lab,"%>=2 sites",sep=""),paste(SiteStatistic[which(SiteStatistic[,2]>=max(SiteStatistic[,2]))[1],1],"=",max(SiteStatistic[,2])," sites",sep=""),paste("Mean Frequency=",round(mean(Freq,na.rm=TRUE),2),"%",sep=""))
ModifiedSiteAnnot <-rbind(ModifiedSiteAnnot,paste("Site:",as.character(tonum[1]+tonum[2]),sep=""),paste("Peptide:",as.character(tonum[3]+tonum[4]),sep=""),paste("Protein:",as.character(tonum[5]+tonum[6]),sep=""))
write.table(ModifiedSiteAnnot,paste(path,"ModifiedSiteAnnot.txt",sep=""),row.names=FALSE,col.names=FALSE,sep="\t")

#venn图绘制
VennPath <- createdir(paste(path,"Venn",sep=""))
VennPath_inner <- createdir(paste(VennPath,"组内",sep="/"))
venncolor <- c("#473C8B","#EE4000","#FFA500","#458B00","#9A32CD")
#组内venn绘制函数
innervenn <- function(set,mname,mpep,mpro,path,venncolor,group){
  wb <- createWorkbook()
  addWorksheet(wb,"sheet1",gridLines = TRUE)
  outlist <- c(1:nrow(set))
  myname <- c("outlist")
  tpeplist <- c(1:nrow(set))
  tprolist <- c(1:nrow(set))
  for (i in 1:ncol(set)) {
    flag <- which(is.na(set[,i]))
    peplist <- c(mpep[-flag],rep(NA,length(flag)))
    prolist <- c(mpro[-flag],rep(NA,length(flag)))
    myname <- c(myname,paste0(mname[i],'_Pep'),paste0(mname[i],'_Pro'))
    outlist <- data.frame(outlist,peplist,prolist,stringsAsFactors = F)
    tpeplist <- data.frame(tpeplist,peplist,stringsAsFactors = F)
    tprolist <- data.frame(tprolist,prolist,stringsAsFactors = F)
  }
  colnames(outlist) <- myname
  outlist <- outlist[,-1]
  writeData(wb, sheet="sheet1",outlist,colNames=TRUE,rowNames=FALSE)
  saveWorkbook(wb,paste0(path,"/venn_inner_",group,".xlsx"),overwrite =TRUE)
  tpeplist <- tpeplist[,-1]
  tprolist <- tprolist[,-1]
  margin_dis <- ifelse(nchar(mname[1])>12,0.1,0.05)
  venn <- venn.diagram(as.list(tpeplist),category.names=mname,lwd=1,lty=2,cat.cex=2,cex=2,col=venncolor[1:ncol(set)],fill=venncolor[1:ncol(set)],cat.col=venncolor[1:ncol(set)],reverse=TRUE,filename =NULL,margin=margin_dis,na="remove",scaled=F)
  png(filename =paste(path,"/venn_Pep_",enc2native(group),".png",sep="") ,width = ifelse(ncol(set)>=3,25,18),height = ifelse(ncol(set)>=3,25,18),units ="cm",bg="white",res=300) 
  grid.draw(venn)
  dev.off()
  venn <- venn.diagram(as.list(tprolist),category.names=mname,lwd=1,lty=2,cat.cex=2,cex=2,col=venncolor[1:ncol(set)],fill=venncolor[1:ncol(set)],cat.col=venncolor[1:ncol(set)],reverse=TRUE,filename =NULL,margin=margin_dis,na="remove",scaled=F)
  png(filename =paste(path,"/venn_Pro_",enc2native(group),".png",sep="") ,width = ifelse(ncol(set)>=3,25,18),height = ifelse(ncol(set)>=3,25,18),units ="cm",bg="white",res=300) 
  grid.draw(venn)
  dev.off()
}
for(i in 1:length(group)){
  set <- ModifiedSite_new1[,paste0("Intensity ",samples[which(samples[,3] == group[i]),2])]
  if(is.data.frame(set)){
    SampleName <- sub("Intensity ","",colnames(set))
    if(length(SampleName)<=5&length(SampleName)>=2)
      innervenn(set = set,mname = SampleName,mpep = ModifiedPep,mpro = ModifiedPro,path = VennPath_inner,venncolor = venncolor,group = group[i])
  }
}

# 组间Venn(限每组5次重复，最多5组)  每组样品有1个通道有值才确定蛋白表达
# ****************************************************************************************************************************************************
VennPipe <- function(set,Type,path,group,venncolor){
  typepath <- createdir(paste0(path,"/",Type))
  margin_dis <- ifelse(max(nchar(group))>12,0.1,0.05)
  flag <- ifelse(Type=="PeptideVenn",ncol(set)-1,ncol(set))
  if(flag%%2==0){
    nums <- seq(2,flag,by=2)
  }else{
    nums <- seq(1,flag,by=2)
  }
  if(length(group)==2){
    venn <- venn.diagram(as.list(set[,nums]),category.names=group,lwd=1,lty=2,cat.cex=2,cex=2,cat.pos=0,col=venncolor[1:length(group)],fill=venncolor[1:length(group)],cat.col=venncolor[1:length(group)],reverse=TRUE,filename =NULL,margin=0.1,na="remove",scaled=F)
  }else{
    venn <- venn.diagram(as.list(set[,nums]),category.names=group,lwd=1,lty=2,cat.cex=2,cex=2,col=venncolor[1:length(group)],fill=venncolor[1:length(group)],cat.col=venncolor[1:length(group)],reverse=TRUE,filename =NULL,margin=0.1,na="remove",scaled=F)
  }
  png(filename =paste0(typepath,"/",length(nums),"-Set-Venn.png") ,width = ifelse(length(group)>=3,25,18),height = ifelse(length(group)>=3,25,18),units ="cm",bg="white",res=300) 
  grid.draw(venn)
  dev.off()
  vset <- set[,nums]
  colnames(vset) <- group
  resultout <- get.venn.partitions(as.list(vset),force.unique = TRUE)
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
  write.table(result,file=paste0(typepath,"/",length(nums),"-Set-Venn.csv"),sep=",",na=" ",row.names = FALSE, col.names = TRUE)
}
VennPath_out <- createdir(paste(VennPath,"组间",sep="/"))
set <- c(1:nrow(ModifiedSite_new1))
mname <- c("set")
for (i in 1:length(group)) {
  LFQ_g<-LFQ[,paste0("Intensity ",samples[which(samples[,3] == group[i]),2])]
  if(!is.data.frame(LFQ_g)){
    LFQ_g<-as.data.frame(LFQ_g)
    colnames(LFQ_g) <- paste0("Intensity ",samples[which(samples[,3] == group[i]),2])
  }
  flag <-which(apply(LFQ_g, 1, function(x){ifelse((length(x)-sum(is.na(x)))>=1,TRUE,FALSE)})==TRUE)
  groupset <-  cbind(ModifiedPep[flag],ModifiedPro[flag],LFQ_g[flag,])
  colnames(groupset) <- c("ModifiedPep","Protein",colnames(LFQ_g))
  set <- data.frame(set,c(ModifiedPep[flag],rep(NA,nrow(LFQ_g)-length(flag))),c(ModifiedPro[flag],rep(NA,nrow(LFQ_g)-length(flag))),stringsAsFactors = F)
  mname <- c(mname,paste0(group[i],'_Pep'),paste0(group[i],'_Pro'))
  write.table(groupset,file=paste(VennPath,"/组间","/",group[i],".csv",sep=""),sep=",",na=" ",row.names = FALSE, col.names = FALSE)
}
colnames(set) <- mname
set <- set[,-1]
if(length(group)<=5&length(group)>=2){
  VennPipe(set=set,path = VennPath_out,Type = "PeptideVenn",group = group,venncolor=venncolor)
  VennPipe(set=set,path = VennPath_out,Type = "ProteinVenn",group = group,venncolor=venncolor)
}
log1<-list.files(getwd(),pattern="log")
file.remove(paste(getwd(),"/",log1,sep=""))

# Molecular Weight Distribution
# *****************************************************************************************************************
break.points <- c(seq(0,5000,by=200),Inf)
label <- levels(cut(MW,break.points))  
# 绘制频率表
Frequency <- table(cut(MW,break.points))        # 频数表
Freq <- prop.table(Frequency)*100               # 频率表,prop.table()函数可将频数转化为频率 
x <- data.frame(label,as.vector(Frequency),as.vector(Freq),cumsum(as.vector(Freq)),type=rep("Molecular Weight Distribution",length(Frequency)),stringsAsFactors = F)
colnames(x) <- c("Label","Frequency","Freq","Cumulative_Freq","type")
x$Label <- factor(x$Label,levels = x$Label)
# 绘图
p1 <- ggplot(x,aes(x=Label,y=Frequency))+geom_bar(stat = "identity",fill="grey")+ theme_bw() +
  labs(x="Molecular(kDa)",y=paste0("The Number of ", other.type, " Proteins"))+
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
  labs(x="Molecular(kDa)",y=paste0("The Percentage of ", other.type, " Proteins"))+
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
# 绘制频率表
Frequency <- table(cut(Score,break.points))     # 频数表
Freq <- prop.table(Frequency)*100               # 频率表,prop.table()函数可将频数转化为频率
x <- data.frame(label,as.vector(Frequency),as.vector(Freq) ,cumsum(as.vector(Freq)),type=rep("Score Distribution",length(Frequency)),stringsAsFactors = F)
colnames(x) <- c("Label","Frequency","Freq","Cumulative_Freq","type") #标签，频数，频率，累积频率
x$Label <- factor(x$Label,levels = x$Label)
QC <-100-round(x[grep(",60]",x[,1],fixed=TRUE),4],2)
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
  annotate("text",x="(100,120]",y=max(x$Frequency)*1.06,label=paste("Percentage =",QC,"%(Score>60)",sep=""))+
  annotate("text",x="(80,100]",y=max(x$Frequency)*1.13,label=paste("Median Score = ",Median,sep=""))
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
annot <-paste("Median Score = ",Median,"\n","Percentage =",QC,"% (Score>60)",sep="")
write.table(annot,paste0(path,"PeptideScore.txt"),row.names=FALSE,col.names=FALSE,sep=",")

# Peptide Length Distribution
# ********************************************************************************************************************
SeqLen <- ModifiedSite_new1$`Sequence length`  # 获取每条肽段序列长度存入变量SeqLen
break.points <-c(seq(1,max(SeqLen),by=2),Inf)        
label <- levels(cut(SeqLen,break.points))
Frequency <- table(cut(SeqLen,break.points))
Freq <- as.vector(Frequency) /sum(as.vector(Frequency) )*100
pep_length <- data.frame(lab=label,freq=Freq,type=rep(paste0("The Length Distribution of ", other.type, " Peptides"),length(label)),stringsAsFactors = F)
pep_length$lab <- factor(pep_length$lab,levels = pep_length$lab[1:nrow(pep_length)])
png(filename = paste(path, other.type,"_Peptide_Length_Distribution.png",sep=""),width = 23,height = 12,units ="cm",bg="white",res=300)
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
png(filename =paste(path,"MassError_Distribution.png",sep=""),width = 23,height = 12,units ="cm",bg="white",res=300)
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
#丰度比(Ratio)函数
protein_ratio_pic <- function(logFC,filepath){
  Xlim <- ceiling(max(abs(range(logFC,na.rm=TRUE))))  # 确定坐标轴范围,取整函数:ceiling()是上取; floor()是下取
  pratio <- data.frame(lab=factor(levels(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1))),levels = levels(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1)))), #横坐标
                       freq=as.vector(table(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1)))), #频数
                       type=rep(paste0(other.type, " Peptide Ratio Distribution"),length(seq(-Xlim,Xlim+0.1,by=0.1))-1),stringsAsFactors = F)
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
    write.table(sigB,file = paste0(path,"/sigB.txt"),col.names = TRUE,row.names = F,sep = "\t",quote = F)
  }
  print(paste0(script.path, "significanceAB/cala_SigAB.exe ", path, " ", type))
  system(paste0(script.path, "significanceAB/cala_SigAB.exe ", path, " ", type))
  sig <- read.table(paste0(path, "/result_sig", type, ".txt"), header = FALSE, sep = '\t',quote = "",stringsAsFactors = FALSE)[,1]
  return(sig)
}

extract_dif <- function(dif, uniq, uniq_quantify_flag_up, uniq_quantify_flag_down, difpath, groupvs, fixlength, wb){
  dif1 <- subset(dif,(dif[,ncol(dif)-1]>fc|dif[,ncol(dif)-1]<(1/fc))&dif[,ncol(dif)]<0.05)
  dif1 <- dif1[order(-dif1[,ncol(dif1)-1]),]
  len1 <- nrow(subset(dif1,dif1[,ncol(dif1)-1]>fc))
  len2 <- nrow(dif1)-len1
  dif <- rbind(dif1,subset(dif,dif[,ncol(dif)-1]<=fc&dif[,ncol(dif)-1]>=(1/fc)&dif[,ncol(dif)]<0.05),subset(dif,dif[,ncol(dif)]>=0.05))
  dif_list<-c(dif1[,1],uniq[,1])
  dif_list<-dif_list[!duplicated(dif_list)]        #删除冗余蛋白
  write.table(dif_list,paste(difPath,"diff_list.txt",sep=""),row.names=F,col.names=F,quote=F) #输出diff_list
  
  #形成diff_display
  zj <- data.frame(group=rep(groupvs,4),seqs=c(length(which(dif1[,ncol(dif1)-1]>10)),length(which(dif1[,ncol(dif1)-1]<10&dif1[,ncol(dif1)-1]>fc))
                                               ,length(which(dif1[,ncol(dif1)-1]>0.1&dif1[,ncol(dif1)-1]<1/fc)),length(which(dif1[,ncol(dif1)-1]<0.1))),
                   col=c("xu","u","d","xd"))
  
  #cluster输出
  cluster_path <- createdir(paste(difPath,"/CLUSTER/",sep=""))
  if(nrow(dif1)<5){
    write.table("差异蛋白数目少，无法进行聚类分析",paste(cluster_path,"/备注.txt",sep=""),row.names=F,col.names=F,quote=F)
  }else{
    IDs<-c(1:nrow(dif1))
    for (j in 1:nrow(dif1)) {
      IDs[j]<-paste(dif1[j,1],'-',dif1$`Modified peptide`[j],'-', '(', dif1$PTMLocation[j],')',sep = "")
    }
    cluster <- unique(data.frame(IDs,dif1[,grep("Intensity ",colnames(dif1))],stringsAsFactors = F,check.names = F))
    colnames(cluster) <- c("ID",sub("Intensity ","",colnames(cluster)[-1]))
    write.table(cluster,file=paste(cluster_path,"/1.txt",sep=""),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    if(ncol(cluster) == 3){
      med <- apply(cluster[,-1], 2, median, na.rm=TRUE)
      cluster_result <- data.frame(cluster[,1], log2(cluster[,2]/med[1]), log2(cluster[,3]/med[2]), stringsAsFactors = FALSE)
      colnames(cluster_result) <- colnames(cluster)
      cluster <- cluster_result
    }else{
      cluster <- matrix(as.numeric(as.matrix(cluster[,-1])),nrow=nrow(cluster),dimnames=list(cluster[,1],colnames(cluster)[-1]))
      cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
      cluster <- data.frame(ID=unique(IDs),cluster,stringsAsFactors = F,check.names = F)
    }
    write.table(cluster,file=paste0(cluster_path,"cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
  }
  
  #annot输出
  annot_dif <- data.frame(Protein=dif1[,1],"Amino acid"=dif1$`Amino acid`,Position=dif1$Position,dif1[,(ncol(dif1)-1):ncol(dif1)],stringsAsFactors=FALSE,check.names=F)
  annot_uniq <- data.frame(Protein=uniq[,1],"Amino acid"=uniq$`Amino acid`,Position=uniq$Position,foldchange=c(rep("up",length(uniq_quantify_flag_up)),rep("down",length(uniq_quantify_flag_down))),
                           pvalue=rep("-",nrow(uniq)),stringsAsFactors=FALSE,check.names=F)
  colnames(annot_uniq) <- colnames(annot_dif)
  annot <- rbind(annot_dif,annot_uniq)
  write.table(annot,paste0(difPath,"1.txt"),sep='\t',row.names=FALSE,col.names=TRUE,quote=FALSE)
  
  #形成差异motif文件夹
  motif_dir <- createdir(paste0(difPath,"/motif"))
  #形成差异肽段上调motif的序列文件
  if(len1>0|length(uniq_quantify_flag_up)>0){
    motif.up <- createdir(paste0(motif_dir, "/up"))
    diff1 <- dif1[1:len1,]
    if(nrow(diff1[is.na(diff1$MotifSequence),]) > 0){
      diff1 <- diff1[-which(is.na(diff1$MotifSequence)), ] 
    }
    diff2 <- uniq[1:length(uniq_quantify_flag_up),]
    if(nrow(diff2[is.na(diff2$MotifSequence),])> 0){
      diff2 <- diff2[-which(is.na(diff2$MotifSequence)), ]
    }
    write.table(unique(c(diff1$MotifSequence,diff2$MotifSequence)), paste0(motif.up,"/motif.txt"),col.names = FALSE,row.names = FALSE,quote = F)
  }
  #形成差异肽段下调motif的序列文件
  if(len2>0|length(uniq_quantify_flag_down)>0){
    motif.down <- createdir(paste0(motif_dir, "/down"))
    diff3 <- dif1[(len1+1):nrow(dif1),]
    if(nrow(diff3[is.na(diff3$MotifSequence),])> 0){
      diff3 <- diff3[-which(is.na(diff3$MotifSequence)), ]
    }
    diff4 <- uniq[(length(uniq_quantify_flag_up)+1):nrow(uniq),]
    if(nrow(diff4[is.na(diff4$MotifSequence),])> 0){
      diff4 <- diff4[-which(is.na(diff4$MotifSequence)), ]
    }
    write.table(unique(c(diff3$MotifSequence,diff4$MotifSequence)), paste0(motif.down,"/motif.txt"),col.names = FALSE,row.names = FALSE,quote = F)
  }
  
  #输出excel
  #标色参数
  sty1<-createStyle(fgFill="red")
  sty2<-createStyle(fgFill="#92D050")
  
  #形成差异sheet
  sheetname1<-paste0(groupvs,"显著性差异分析")
  setwidths <- c(rep(10,fixlength),rep(12,ncol(dif)-fixlength))
  creatsheets(wb,sheetname1,setwidths,nrow(dif),ncol(dif))
  addStyle(wb,sheetname1,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname1,createStyle(fgFill = "#4682B4"), rows = 1, cols = grep("Intensity ", colnames(dif)), gridExpand = TRUE,stack=TRUE)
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
  sheetname2<-paste0(groupvs,"有无差异分析")
  setwidths <- c(rep(10,fixlength),rep(12,ncol(uniq)-fixlength))
  creatsheets(wb,sheetname2,setwidths,nrow(uniq),ncol(uniq))
  addStyle(wb,sheetname2,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname2,createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):ncol(uniq), gridExpand = TRUE,stack=TRUE)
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
  record<-c(groupvs,paste0(len1,"(",round(len1/nrow(ModifiedSite_new1),3)*100,")"),paste0(len2,"(",round(len2/nrow(ModifiedSite_new1),3)*100,")"),
            paste0(len1+len2,"(",round((len1+len2)/nrow(ModifiedSite_new1),3)*100,")"),length(uniq_quantify_flag_up),length(uniq_quantify_flag_down))
  return(list(one = zj, two = record))
}

#输出计算sigA或sigB的差异比较组的函数
export_dif_sigAB <- function(LFQ_1,LFQ_2,new_protein,fixlength,group1,group2,path,wb,protein_ratio_pic){
  if(!dir.exists(path))
    dir.create(path)
  remove_flag <- union(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))>=(length(x)/2))})==TRUE),
                       which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))>=(length(x)/2))})==TRUE))
  #有无差异的输出
  uniq_quantify_flag_up <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE),
                                     which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))==length(x))})==TRUE))
  uniq_quantify_flag_down <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))==length(x))})==TRUE),
                                       which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE))
  uniq_quantify_flag <- c(uniq_quantify_flag_up,uniq_quantify_flag_down)
  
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
  sig <- calc.sigAB(apply(total, 1, sum), as.data.frame(export_quantify[,ncol(export_quantify)]), opt$sig, path)
  export_quantify$sig <- sig
  colnames(export_quantify)[ncol(export_quantify)] <- paste0("Significance ", opt$sig)
  dif <- export_quantify
  rm(export_quantify)
  uniq<- data.frame(new_protein[uniq_quantify_flag,1:fixlength],LFQ_1[uniq_quantify_flag,],LFQ_2[uniq_quantify_flag,],stringsAsFactors = F,check.names = F)
  colnames(uniq)[(fixlength+1):ncol(uniq)] <- c(colnames(LFQ_1),colnames(LFQ_2))
  result <- extract_dif(dif, uniq, uniq_quantify_flag_up, uniq_quantify_flag_down, difpath, paste0(group1,"_vs_",group2), fixlength, wb)
  return(result)
}

groupVs<-read.table('groupvs.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)  #读取需要生信分析的差异组数
record<-c("group","Increased(%)","Decreased(%)","all(%)","presence","absence")  #存储各个比较组的差异蛋白数目和各个比较组的相关系数
wb<-createWorkbook()
#形成diff_display.png的准备数据
diff_display <- data.frame(group="group",seqs=1,col="a")
for (i in 1:nrow(groupVs)) {
  difPath <- createdir(paste0(getwd(),"/",groupVs[i,1],"/"))
  group1<-unlist(strsplit(groupVs[i,1],"_vs_"))[1]
  group2<-unlist(strsplit(groupVs[i,1],"_vs_"))[2]
  LFQ_1<-LFQ[,paste0("Intensity ",samples[which(samples[,3] == group1),2])]
  if(!is.data.frame(LFQ_1)){
    LFQ_1 <- as.data.frame(LFQ_1)
    colnames(LFQ_1) <- paste0("Intensity ",samples[which(samples[,3] == group1),2])
  }
  LFQ_2<-LFQ[,paste0("Intensity ",samples[which(samples[,3] == group2),2])]
  if(!is.data.frame(LFQ_2)){
    LFQ_2 <- as.data.frame(LFQ_2)
    colnames(LFQ_2) <- paste0("Intensity ",samples[which(samples[,3] == group2),2])
  }
  if((ncol(LFQ_1)>=2&ncol(LFQ_2)>=2)){
    quantify_flag <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE),
                               which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE))
    uniq_quantify_flag_up <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE),
                                       which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))==length(x))})==TRUE))
    uniq_quantify_flag_down <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))==length(x))})==TRUE),
                                         which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE))
    uniq_quantify_flag <- c(uniq_quantify_flag_up,uniq_quantify_flag_down)
    dif <- data.frame(ModifiedSite_new1[quantify_flag,1:fixlength],LFQ_1[quantify_flag,],apply(LFQ_1[quantify_flag,],1,mean,na.rm=TRUE),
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
      PValue<-(-log10(pvalue))                                                 # P值列名设置为Pvalue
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
      total <- data.frame(LFQ_1[quantify_flag,],LFQ_2[quantify_flag,],stringsAsFactors = F,check.names = F)
      sig <- calc.sigAB(apply(total, 1, sum), as.data.frame(dif[,ncol(dif)]), opt$sig, difPath)
      dif$sig <- sig
      colnames(dif)[ncol(dif)] <- paste0("Significance ", opt$sig)
    }
    uniq <- data.frame(ModifiedSite_new1[uniq_quantify_flag,1:fixlength],LFQ_1[uniq_quantify_flag,],LFQ_2[uniq_quantify_flag,],stringsAsFactors = F,check.names = F)
    out <- extract_dif(dif, uniq, uniq_quantify_flag_up, uniq_quantify_flag_down, difpath, paste0(group1,"_vs_",group2), fixlength, wb)
    diff_display <- rbind(diff_display, out$one)
    record<-rbind(record, out$two)
    # 绘制丰度比(Ratio)分布图
    # ********************************************************************************************
    protein_ratio_pic(logFC = logFC,filepath = paste0(path,"/Ratio_Distribution_",group1,"_vs_",group2,".png"))
  }else{
    out <- export_dif_sigAB(LFQ_1,LFQ_2,ModifiedSite_new1,fixlength,group1,group2,difPath,wb,protein_ratio_pic)
    diff_display <- rbind(diff_display, out$one)
    record<-rbind(record, out$two)
  }
}

#oneway单独列出表格
file_oneway<-paste(getwd(),"/oneway.txt",sep = "")
if(file.exists(file_oneway)){
  oneway<-read.table(file_oneway,header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)  #读取需要生信分析的oneway差异组数
  for (i in 1:nrow(oneway)) {
    difPath <- createdir(paste(getwd(),"/",gsub("\\|","_",oneway[i,1],perl = TRUE),"_oneway","/",sep=""))
    LFQ_v <- c(1:nrow(ModifiedSite_new1))
    LFQ_G <- c(1:nrow(ModifiedSite_new1))
    pan_num <- c(1:nrow(ModifiedSite_new1)) #筛选至少有两个样品组中每一组都有至少两个通道有值的
    tmp<-c(1:nrow(ModifiedSite_new1)) #筛选大于一半通道有值的
    g <- unlist(strsplit(oneway[i,1],"\\|",perl = TRUE))
    for (j in 1:length(g)) {
      LFQ_t<-LFQ[,paste0("Intensity ",samples[which(samples[,3] == g[j]),2])]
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
    for (j in 1:nrow(ModifiedSite_new1)) {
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
    dif <- data.frame(ModifiedSite_new1[,c(1:fixlength)],LFQ_v,"ANOVA p value"=pvalue,"post-hoc"=post_hoc,stringsAsFactors = F,check.names = F)
    quant_pep <- intersect(which(apply(tmp, 1, function(x){sum(x==TRUE)}) == ncol(tmp)),which(pvalue<0.05))
    write.table(dif[quant_pep,1][!duplicated(dif[quant_pep,1])],paste0(difPath,"/diff_list.txt"),row.names=F,col.names=F,quote=F)
    
    record<-rbind(record,c(paste(gsub("\\|","_",oneway[i,1],perl = TRUE),"_oneway",sep=""),"-","-",paste(length(quant_pep),"(",round(length(quant_pep)/nrow(ModifiedSite_new1),3)*100,")",sep=""),"-","-"))
    
    cluster_path <- createdir(paste(difPath,"/CLUSTER/",sep=""))
    IDs<-c(1:length(quant_pep))
    for (j in 1:length(quant_pep)) {
      #IDs[j]<-paste0(dif[quant_pep,2][j],'(',dif[quant_pep,"Amino acid"][j],as.character(dif[quant_pep,"Position"][j]),')')
      IDs[j]<-paste(dif[quant_pep,1][j],'-',dif[quant_pep,"Modified peptide"][j],'-', '(', dif[quant_pep,"PTMLocation"][j],')',sep = "")
    }
    cluster <- data.frame(ID=IDs,dif[quant_pep,(fixlength+1):(ncol(dif)-2)],stringsAsFactors = F,check.names = F)
    colnames(cluster) <- c("ID",sub("Intensity ","",colnames(cluster)[-1]))
    write.table(cluster,file=paste0(cluster_path,"/1.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    cluster <- matrix(as.numeric(as.matrix(cluster[,-1])),nrow=nrow(cluster),dimnames=list(IDs,colnames(cluster)[-1]))
    cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
    cluster <- data.frame(ID=IDs,cluster,stringsAsFactors = F,check.names = F)
    cluster <- unique(cluster)
    write.table(cluster,file=paste0(cluster_path,"cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    
    annot<-data.frame(Protein=dif[quant_pep,1],"Amino acid"=dif[quant_pep,"Amino acid"],Positon=dif[quant_pep,"Position in peptide"],
                      "post-hoc"=dif[quant_pep,ncol(dif)],"ANOVA p value"=dif[quant_pep,ncol(dif)-1],stringsAsFactors=FALSE,check.names=F)
    write.table(annot,paste(difPath,"/1.txt",sep=""),sep='\t', row.names=F,col.names=TRUE,quote=F)
    
    #形成差异motif文件
    motif_dir <- createdir(paste0(difPath,"/motif"))
    #creat_motif(dif[quant_pep,"Sequence window"],paste0(motif_dir,"/motif.txt")) 
    diff1 <- dif[quant_pep,]
    if(length(diff1[is.na(diff1$MotifSequence)]) > 0){
      diff1 <- diff1[-which(is.na(diff1$MotifSequence)), ]
    }
    write.table(unique(diff1$MotifSequence), paste0(motif_dir,"/motif.txt"),col.names = FALSE,row.names = FALSE,quote = F)
    
    sheetname<-gsub("\\|","_",as.character(oneway[i,1]),perl = TRUE)
    if(nchar(sheetname) >31){
      sheetname <- substr(sheetname,1,31)
    }
    setwidths <- c(rep(10,fixlength),rep(12,ncol(dif)-fixlength))
    creatsheets(wb,sheetname,setwidths,nrow(dif),ncol(dif))
    addStyle(wb,sheetname,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#4682B4"), rows = 1, cols = grep("Intensity ", colnames(dif)), gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#528B8B"), rows = 1, cols = (ncol(dif)-1):ncol(dif), gridExpand = TRUE,stack=TRUE)
    addStyle(wb, sheetname, createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(dif), gridExpand = TRUE,stack=TRUE)
    writeData(wb,sheet=sheetname,dif,colNames=TRUE,rowNames=FALSE)
  }
}
saveWorkbook(wb,paste(path_excel,"附件2_修饰肽段显著性差异分析列表.xlsx",sep = ""),overwrite =TRUE)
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
write.table(record,file="原始记录.txt",sep="\t",na=" ",row.names = FALSE, col.names =FALSE,quote=FALSE)

#确定坐标的函数，计算两边坐标的比例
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

#绘制差异蛋白展示图
if(nrow(diff_display) > 1){
  write.table(diff_display[-1,],file = paste0(path,"/diff_display.txt"),sep = "\t",row.names = FALSE, col.names =TRUE,quote=FALSE)
  data <- diff_display[-1,]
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
  png(filename = paste0(path,"/dif_display.png"),width = 15,height = 8,units ="cm",bg="white",res=300)
  print(gp)
  dev.off()
}

