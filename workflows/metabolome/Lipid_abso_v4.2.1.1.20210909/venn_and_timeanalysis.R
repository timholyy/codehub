#本代码适用于新版代谢组学查库数据
#11.04 加入删除原adduct列的代码
#11.09 加入Ref_Compound到Species列用kegg id筛选的规则、从name改为用kegg id完成后续富集内容
#12.01加入RSD>50%和maxint<1000删除的规则
Arg <- commandArgs(T)
path <- as.character(Arg[1])
#path <- 'E:\\P20200902883'
#pairornot <- 0
#delSpecialName <- 1

#options(stringsAsFactors = FALSE)
#if (!require("pacman")){
#  install.packages("pacman", dep=TRUE, repos='https://mirrors.tuna.tsinghua.edu.cn/CRAN/')
#  if(!require("pacman")){
#    stop("安装失败")
#  }
#}

#p_load(openxlsx, stringr, dplyr,  reshape2, ggplot2, tidyr)
setwd(path)
library(openxlsx)
library(dplyr)
vennflower = function(path,ion){
  vennflower = "python3 /database/metabolome/Lipid_abso_v3.1.1.1.20210416/vennflowerforread_lip.py"
  job1 = paste0(vennflower," --result ",path,"/报告及附件/附件1.Lipidomics表.xlsx"," --outfile ",path,"/lip_diff.xls")
print(job1)
system(job1)
  database = read.table(paste0(path,"/lip_diff.xls"),sep="\t",header=T)
colnamelist = colnames(database)
  if(length(colnamelist)<3){
    write.table(file=paste0(path,"/vennResult.txt"),"比较组个数少于2组，venn分析结果为空！")
  }else if(length(colnamelist)<7){
library(venn)
listall = list()
for(eachcol in colnamelist){
  listall[[eachcol]] = database[,eachcol]
}
pdf(paste0(path,"/lip_vennDiff.pdf"), width = 6, height = 6)
venn(listall,zcolor = 'style')
dev.off()
png(paste0(path,"/lip_vennDiff.png"), width = 1500, height = 1500, res = 200, units = 'px')
venn(listall,zcolor = 'style')
dev.off()
  }else{
    library("UpSetR")
    df = as.data.frame(database[,2:length(database)])
    pdf(paste0(path,"/lip_vennDiff.pdf"), width = 6, height = 6)
    #par(mar=c(1,1,1,1))
    a = upset(df,sets=colnames(df))
    print(a)
    dev.off()
    png(paste0(path,"/lip_vennDiff.png"), width = 1500, height = 1500, res = 200, units = 'px')
    #par(mar=c(1,1,1,1))
    b = upset(df,sets=colnames(df))
    print(b)
    dev.off()
  }
}
xlsx_path <- paste0(path,"/报告及附件/附件2 Result/04. Lipid Concentration Analysis/Species/Venn/")
dir.create(xlsx_path)
vennflower(path,"POS")
vennflower(path,"NEG")

if(file.exists(paste0(xlsx_path,"/vennResult.txt"))){
  file.remove(paste0(xlsx_path,"/vennResult.txt"))}
file.copy(paste0(path,"/vennResult.txt"),xlsx_path)

if(!dir.exists(xlsx_path)) dir.create(xlsx_path)
file.copy(paste0(path,"/lip_diff.xls"),xlsx_path)
file.copy(paste0(path,"/lip_vennDiff.pdf"),xlsx_path)
file.copy(paste0(path,"/lip_vennDiff.png"),xlsx_path)
file.remove(paste0(path,"/lip_vennDiff.pdf"))
file.remove(paste0(path,"/lip_vennDiff.png"))


###################  趋势分析  ################
#paste0("报告及附件/附件1_代谢物定性定量结果表.xlsx")
if(file.exists(paste0(path,"/报告及附件/附件1.Lipidomics表.xlsx"))){
  print("###  趋势分析  ####")
  library(dplyr)
  library(openxlsx)
  library(Mfuzz)
  library(readxl)
  mfuzz.result <- function(samples, new_protein, result.path){
          # 局部定义函数 和变量
          sty<-createStyle(fontName = "Arial", fontSize = 10)
          sty_center<-createStyle(halign="center",valign="center",wrapText=TRUE)
          creatsheets <- function(wb,sheetname,setwidths,totalrow,totalcol){
          addWorksheet(wb, sheetname,gridLines = TRUE)
          addStyle(wb, sheet=sheetname, sty, rows = 1:(totalrow+1), cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
          addStyle(wb, sheet=sheetname, sty_center, rows = 1, cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
          setRowHeights(wb, sheet=sheetname, rows=1, heights=38.25)
          setColWidths(wb,sheet = sheetname,cols =1:totalcol ,widths = setwidths)
          }
  a <- filter(samples, V2!="QC")
  ngroup = length(unique(a$V2))
  if(ngroup > 2){
      a$V2 <- factor(a$V2, levels = unique(a$V2))

      mfuzz.data <- c(1:nrow(new_protein))
      for (g in levels(a$V2)) {
        mfuzz.data <- data.frame(mfuzz.data, apply(new_protein[,a[a$V2==g,1]], 1, mean, na.rm = TRUE))
      }
      mfuzz.data <- mfuzz.data[,-1]
      colnames(mfuzz.data) <- levels(a$V2)
      rownames(mfuzz.data) <- new_protein[,1]
      mfuzz.data <- as.matrix(mfuzz.data)
      mfuzz.data <- new("ExpressionSet",exprs = mfuzz.data)
      mfuzz.r <- filter.NA(mfuzz.data, thres=0.25)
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
          print("p2")
      mfuzz.cluster <- mfuzz.cluster[,-1]
      creatsheets(wb,"Cluster",15,nrow(mfuzz.cluster),ncol(mfuzz.cluster))
      writeData(wb,sheet="Cluster",mfuzz.cluster,colNames=TRUE,rowNames=FALSE)
      saveWorkbook(wb,paste0(result.path,"/lip_Mfuzz.cluster.xlsx"),overwrite =TRUE)

      png(filename = paste0(result.path,'/lip_mfuzz.png'),width = 20,height = 20, units = "cm", res = 300)

      mfuzz.plot2(mfuzz.s,cl=cl,mfrow=c(3,3),time.labels=levels(a$V2),xlab="",x11=FALSE)

      dev.off()

      pdf(file = paste0(result.path,'/lip_mfuzz.pdf'),width = 10,height = 10)
      mfuzz.plot2(mfuzz.s,cl=cl,mfrow=c(3,3),time.labels=levels(a$V2),xlab="",x11=FALSE)
      dev.off()
      # png(filename = paste0(result.path,'/lip_dmin.png'),width = 20,height = 20, units = "cm", res = 300)
      # Dmin(mfuzz.s,1.25,crange=seq(4,15,1),repeats=3,visu=TRUE)
      # dev.off()
      # pdf(file = paste0(result.path,'/lip_dmin.pdf'),width = 10,height = 10)
      # Dmin(mfuzz.s,1.25,crange=seq(4,15,1),repeats=3,visu=TRUE)
      # dev.off()
  }else{
    print(paste0(result.path,"/resultOfMfuzz.txt"))
    write.table(file = paste0(result.path,"/resultOfMfuzz.txt"),"项目组数小于3组，趋势分析为空")
  }
}



  #evaluationpath = paste0(path,"/报告及附件/附件2 Result/03. Lipid Composition Analysis/")
  #if(!dir.exists(evaluationpath)) dir.create(evaluationpath)
  #dir.create(evaluationpath, recursive = T,showWarnings = F)
  #samples<-read.table('samples.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)
  print(paste0(path,"/newname.xlsx"))
  samples <- read.xlsx(paste0(path,"/newname.xlsx"),sheet=1,colNames=T, check.names = F)
  colnames(samples) <- c("V1","V2")
  groupfs = read.table(paste0(path,"/groupvs.txt"),header=0,sep="\t",stringsAsFactors=F)
  print(groupfs)
  for(i in c(1:length(groupfs$V1))){
    groupvs = groupfs$V1[i]
    print(groupvs)
    if( grepl("_vs_",groupvs)){

      groupss<- unlist(strsplit(groupvs,split="_vs_"))
      onepath <- paste0(path,"/报告及附件/附件2 Result/04. Lipid Concentration Analysis/Species/Hierarchical Clustering Analysis/",groupvs)
      write.table(file = paste0(onepath,"/resultOfMfuzz.txt"),"项目组数小于3组，趋势分析为空")
      next
    }else{
      groupss <- unlist(strsplit(groupvs,split="\\|"))
      groupvs <- gsub("\\|","_",groupvs)
    }

    samples = samples[(samples$V2 %in% groupss),]

  rownames(samples) <- samples[,1]
  colnames(samples) <- c("V1","V2")
  evaluationpath = paste0(path,"/报告及附件/附件2 Result/04. Lipid Concentration Analysis/Species/Hierarchical Clustering Analysis/",groupvs)
  if(!dir.exists(evaluationpath)) dir.create(evaluationpath)
  new_metpos <- read.xlsx(paste0(path,"/报告及附件/附件1.Lipidomics表.xlsx"),sheet = 1,colNames = T)
  row.names(new_metpos) <- new_metpos[,1]
  mfuzz.result(samples, new_metpos, evaluationpath)
  }
  print("###  趋势分析结束  ####")
}
