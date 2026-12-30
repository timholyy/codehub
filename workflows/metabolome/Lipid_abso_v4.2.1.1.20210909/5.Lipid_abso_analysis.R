#出图形式采用png+pdf,为保证服务器适用，使用默认字体
#如果截断图没有截断且没有legend,把max.fold调大
#参数1：路径
#相关性热图字号待优化
#02.24更新bubbleplot色板
#04.20新增QC文件夹整理
#06.03更新单位：可称重的固体s(solid)：ug/g，液体样本l(liquid)：ug/mL，细胞样品c(cell)：ng
#06.09更新newname
#06.12 No summary function supplied, defaulting to `mean_se()`解决 fun.y改成fun

Arg <- commandArgs(T)
path <- as.character(Arg[1])
#path = "/data/user/zhenyu.lu/ceshi/007P20190801211/"
project <- as.character(tolower(Arg[2]))
#project <- "n"
setwd(path)
print("===============/database/metabolome/Lipid-abso/5.Lipid_abso_analysis.R=====================")
file <- "附件1.Lipidomics表.xlsx"
fold <- 1.5 #用于调整火山图和基于火山图数据绘制的classbar的差异倍数
library(RColorBrewer)
library(openxlsx)
library(gplots)
library(ggplot2)
library(ggrepel)
library(corrplot)
library(stringr)
library(Cairo)
library(scales)
library(reshape2) 
library(psych)
library(Rmisc)
library(ggpubr)
library(grid)

library(dplyr)
library(circlize)
library(igraph)
library(Rgraphviz)
library(RBGL)
library(genefilter)
#windowsFonts(RMN=windowsFont("Times New Roman")) #采用默认字体
#test:
# path <- "E:/01.13-P190113西南林业大学植物脂质绝对定量/苏铁"
# setwd(path)

#样本类型 1:固体solid；2:液体liquid；3:细胞cell；4:蛋白p; 5:n
target_pro <- c("s", "l", "c","p","n")
type <- grep(project, target_pro)
#file_W <- xfile[grep("eight",xfile,fixed = F)]
# weight <- read.xlsx(file_W,sheet = 1,startRow = 1,colNames = TRUE,rowNames = FALSE, detectDates = FALSE, skipEmptyRows = TRUE,
#                     skipEmptyCols = TRUE, rows = NULL, cols = NULL, check.names = FALSE,
#                     namedRegion = NULL, na.strings = "NA", fillMergedCells = FALSE)
# weight[,which(!is.na(weight[1,]))]
Unit <- c(expression(paste("LipidIon (", mu*'g'/'g',")")), expression(paste("LipidIon (", mu*'g'/'mL',")")), 
          "ng/1E7",expression(paste("LipidIon (", 'ng'/mu*'g蛋白',")")),"ng")
if(type==1){
  yname <- Unit[type]
}
if(type==2){
  yname <- Unit[type]
}
if(type==4){
  yname <- Unit[type]
}
if(type==3|type==5){
  yname <- paste0("LipidIon (", Unit[type], ")") 
}
#比较组名太长，不能以sheetnames命名，提前写好tempname.txt(与非靶规则一致)
if(file.exists("tempname.txt")){
  sheetnames <- read.table("tempname.txt", sep = "\t", header=F,check.names=F,stringsAsFactors = FALSE) #保证顺序与表单顺序一致
  sheetnames <- sheetnames[,1]
}else sheetnames <- getSheetNames(file)
sheetnames <- as.vector(sheetnames)
resdata <- read.xlsx(xlsxFile = file, sheet = 1, colNames = T,check.names = F)
if(file.exists("newname.xlsx")){
  newname <- read.xlsx("newname.xlsx", rowNames = F, check.names = F)
  Name <- melt(newname, id = colnames(newname)[1])
  inputname <- dplyr::select(Name, colnames(Name)[1], value) %>% dplyr::filter(value != "")
  names(inputname) <- c("name", "group")
  inputname <- inputname[order(inputname$group),] #01.07  #保证同一组在表单排序在一起
}else{
  samplename <- colnames(resdata)[grep("-\\d+$", colnames(resdata))]
  inputname <- data.frame(name = samplename, group = str_remove(samplename, "-\\d+$"))
}
if ("QC" %in% inputname$group){
  inputname <- rbind(dplyr::filter(inputname, group != "QC"), dplyr::filter(inputname, group == "QC")) 
}

#col1 <- colorRampPalette(c("#7F0000","red","#FF7F00","yellow","white","cyan", "#007FFF", "blue","#00007F"))  # 调色板(深红到深蓝)
col1 <- colorRampPalette(c("#00007F","blue","#007FFF","cyan","white","yellow","#FF7F00", "red", "#7F0000"))  # 调色板(深蓝到深红)
col2 <- colorRampPalette(c("#afb4db","#EE9572","#EEC591","#EED5D2", "#FFEC8B", "#B4EEB4","#A2CD5A","#3CB371","#7bbfea"))
col3 <- colorRampPalette(c("#67001F", "#B2182B", "#D6604D", "#F4A582", "#FDDBC7","#FFFFFF", "#D1E5F0", "#92C5DE", "#4393C3", "#2166AC", "#053061"))
col4 <- colorRampPalette(c("red", "green", "blue"))
col5 <- colorRampPalette(c("#7F0000","red","#FF7F00","yellow","#7FFF7F","cyan", "#007FFF", "blue","#00007F"))
col6 <- colorRampPalette(c("#053061", "#2166AC","#4393C3", "#92C5DE", "#D1E5F0", "#FFFFFF", "#FDDBC7","#F4A582", "#D6604D", "#B2182B","#67001F"))
colpalette <- colorRampPalette(c("#1d953f","#102b6a","#c77eb5", "#ffce7b", "#2585a6", "purple", "#e0861a", "#d71345", "#6b473c", "#78a355", "#fdb933", "#5e7c85", "#411445", "#c37e00", "#bed742","#009ad6","#9d9087","#aa2116","#225a1f","#f3715c","#7bbfea","#dbce8f","#f8aba6"))
pwd <- getwd()
path <- paste(pwd,"/报告及附件/附件2 Result/",sep="")  #结果直接输出到报告及附件文件夹
dir.create(path,recursive = T)
# 定义函数
# 1)ExtractClasses_1()函数----提取class内所有species(Lipidion)数据集,moecular,不饱和键，碳链长度
# *******************************************************************************************************************
ExtractClasses_1 <- function(data,class){
  if (class != "NA"){                                     # 输出所有Classes                                  
    ClassData <-subset(data,Class == class)
  }else{
    ClassData <- data
  }
  if (length(ClassData[,1])!=0){
    #Label <- sub("\\)[+|-].*","\\)",ClassData[,1],perl=TRUE)
    Label <- sub("[+|-].*\\)",")",ClassData[,2],perl=TRUE)  #lipid group信息
    Label <- sub("[+|-].*","",Label ,perl=TRUE)  #lipid group信息
    ClassData <- as.data.frame(ClassData[,-c(1:3)])  
    ClassData$molecular <- Label 
    #rownames(ClassData) <- Label 
    ClassData$bond <- sub('\\w+\\([\\w]*',"",ClassData$molecular,perl=TRUE)
    #ClassData$bond <- sub('\\w+',"",ClassData$bond,perl=TRUE)
    ClassData$bond <- sub('\\)',"",ClassData$bond,perl=TRUE)
    ClassData$bond <- sub("\\:","",ClassData$bond,perl=TRUE) 
    ClassData$bond <- sub('\\D+$',"",ClassData$bond,perl=TRUE)
    #ClassData <- matrix(as.numeric(ClassData),nrow=nrow(ClassData),dimnames=list(Label,colnames(ClassData))) #转换为数值型matrix
    return(ClassData)                                     # 返回matrix数据结构不能够用列名访问变量
  }
}
# 2)ExtractClasses()函数----提取class内所有species(Lipidion)数据集
# *******************************************************************************************************************
ExtractClasses <- function(data,class){
  if (class != "NA"){                                     # 输出所有Classes                                  
    ClassData <-subset(data,Class == class)
  }else{
    ###2021.3.31修改，shenxia
    ###检查数据中是否存在VIP和pvalue列，存在需删除，否则热图会出现p和vip
    if('VIP'%in%colnames(data)){
      vv <- which(colnames(data)=='VIP')
      ClassData <- as.matrix(data[,-c(vv-1,vv)])
    }else{ClassData <- data}
    
  }
  if (length(ClassData[,1])!=0){
    #                        Label <- sub("[+|-]\\w*","",ClassData[,1],perl=TRUE)
    Label <- sub("\\)[+|-].*","\\)",ClassData[,1],perl=TRUE)
    #                        ClassData <- as.matrix(ClassData[,-c(1:5)])
    
    ClassData <- as.matrix(ClassData[,-c(1:3)])  
    ClassData <- matrix(as.numeric(ClassData),nrow=nrow(ClassData),dimnames=list(Label,colnames(ClassData))) #转换为数值型matrix
    return(ClassData)                                     # 返回matrix数据结构不能够用列名访问变量
  }
}
# 3)Differential()函数----计算P值和Ratio
# *******************************************************************************************************************
Differential <- function(data,tab){
  if (length(data[,1]) > 0){
    Pvalue <- c(); Ratio <-c()
    for (i in 1:length(data[,1])){
      #x1 <- data[i,grep(paste(tab[1],"-\\d+$",sep=""),colnames(data),fixed=F)]
      #x2 <- data[i,grep(paste(tab[2],"-\\d+$",sep=""),colnames(data),fixed=F)]
      x1 <- data[i,as.vector(inputname[which(inputname$group ==tab[1]),1])]
      x2 <- data[i,as.vector(inputname[which(inputname$group ==tab[2]),1])]
      if ((sum(is.na(x1)) < length(x1)/2)&(sum(is.na(x2)) < length(x2)/2)){                   # 确保每组样品中>1/2的通道有表达值
        Pvalue[i] <-t.test(x1,x2,alternative ="two.sided",var.equal = TRUE)$p.value
        Ratio[i] <- mean(as.numeric(x1),na.rm=TRUE)/mean(as.numeric(x2),na.rm=TRUE)    #比较组tab1/tab2
      }else{
        Pvalue[i] <- "NA"
        Ratio[i] <- "NA"
      }			 
    }
    Differential <- cbind(data,as.numeric(Pvalue),as.numeric(Ratio))
    colnames(Differential)[(length(Differential[1,])-1):length(Differential[1,])] <- c("Pvalue","Ratio")
    return(Differential)
  }
}
# *******************************************************************************************************************
# 01. QC文件操作
# 按lipid classes分别统计各class鉴定到的species(LipidGroup)个数
# *******************************************************************************************************************
jpgfile <- dir(pattern = "JPG")
if("TRUE" %in% grepl("\\~\\$",jpgfile)){
  jpgfile <- jpgfile[-grep("^\\~\\$",jpgfile)]
}
jpg_RAW <- jpgfile[grep("BPC",jpgfile,fixed = F)]
QCpath <- paste0(path,"/01. QC/")  #结果直接输出到报告及附件文件夹
dir.create(QCpath,recursive = T)
file.copy(paste0(pwd,"/",jpg_RAW),QCpath)
file.copy(paste0(pwd,"/","QCRSD_curve.png"),QCpath)
MVDApath <- paste0(pwd,"/统计分析/")
if(!file.exists("twoway.txt")&!file.exists("significanceA.txt")&!file.exists("significanceB.txt")){
  file.copy(paste0(MVDApath,"QC.png"),QCpath)
  file.copy(paste0(MVDApath,"MultiScatter.png"),QCpath)
  file.copy(paste0(MVDApath,"Hotelling-s T2Range Line Plot.png"),QCpath)
  file.copy(paste0(MVDApath,"MCC.png"),QCpath)
  MVDApath2 <- paste0(path,"/04. Lipid Concentration Analysis/Species/Multivariate Statistical Analysis") 
  dir.create(MVDApath2,recursive = T)
  file.copy(paste0(MVDApath,list.files(MVDApath,include.dirs = TRUE)),MVDApath2)
}
# 01. QC文件操作
# 分组提取数据绘图
# *******************************************************************************************************************
for (w in (1:length(sheetnames))){
  print(sheetnames[w])
  filedata <- read.xlsx(xlsxFile = file, sheet = w, colNames = T,check.names = F)
  #colnames(data) <- str_replace_all(colnames(data),"\\+","--") #修改表头中“--”为“+”
  tab <- str_replace_all(sheetnames[w],"\\s","")
  if (stringr::str_detect(tab, "_vs_")){
    sep <- "_vs_"
    tab <- unlist(strsplit(as.character(tab), "_vs_", perl = TRUE))
  }else{
    sep <- "\\|"
    tab <- unlist(strsplit(as.character(tab), "\\|", perl = TRUE))
    sheetnames[w] <- str_replace_all(sheetnames[w],"\\|","_") 
  }
  #tab <- str_replace_all(tab,"\\+","--")
  GroupNum <- length(tab)  #grouplength

  datapath <- paste(pwd,sheetnames[w],sep = "/")
  dir.create(datapath,recursive = T) 
  ## 01. QC文件操作****************
  if(!file.exists("twoway.txt")&!file.exists("significanceA.txt")&!file.exists("significanceB.txt")){
    MVDApath_group <- paste0(MVDApath,"/",sheetnames[w],"/")
    MVDApath2_group <- paste0(MVDApath2,"/",sheetnames[w],"/")
    dir.create(MVDApath2_group,recursive = T)
    file.copy(paste(MVDApath_group,list.files(MVDApath_group,include.dirs = TRUE),sep = ""),MVDApath2_group)
  }

  ## 01. QC文件操作****************
  
  expr <- c(1:nrow(filedata))
  for (j in (1:GroupNum)) {
    #data1 <- filedata[, grep(paste0("^", tab[j], "-\\d+$"), colnames(filedata))]
    data1 <- filedata[, as.vector(inputname[which(inputname$group ==tab[j]),1])]
    expr <- data.frame(expr, data1, stringsAsFactors = FALSE, check.names = FALSE)
  }

       dataname = filedata$name
  data2 <- filedata[, c(grep("LipidIon",colnames(filedata)),
                        grep("LipidGroup",colnames(filedata)),
                        grep("Class",colnames(filedata)),
                        grep("Fold.Change",colnames(filedata)),
                        grep("P-value",colnames(filedata)),
                        grep("VIP",colnames(filedata)))]
  data3 <- subset(expr, select = -expr)
  data5 <- cbind(data2, data3)
  data5[data5==0] <- NA
  # data5$LipidIon <- gsub("Co\\(Q10\\)","Co\\(40:10\\)",data5$LipidIon)  #待完善Co class书写不规范
  # data5$LipidGroup <- gsub("Co\\(Q10\\)","Co\\(40:10\\)",data5$LipidGroup)
  # data5$LipidIon <- gsub("Co\\(Q9\\)","Co\\(36:9\\)",data5$LipidIon)  #待完善Co class书写不规范
  Co.modi <- function(x){
    tmp <-str_match(x, "Q\\d+")
    tmp_nub  <- str_match(x, "\\d+")
    tar_nub <- (tmp_nub %>% as.numeric()*4) %>% str_c(":",tmp_nub)
    str_replace(x,tmp,tar_nub) 
  } 
  data5[data5$Class == "Co",]$LipidIon  <- Co.modi(data5[data5$Class == "Co",]$LipidIon)
  data5[data5$Class == "Co",]$LipidGroup <- Co.modi(data5[data5$Class == "Co",]$LipidGroup)
  data5[,1] <- as.factor(data5[,1])
  data5[,2] <- as.factor(data5[,2])
  data5[,3] <- as.factor(data5[,3])
  if (GroupNum == 2){
    data4 <- data5[,-c(4:6)]
  }else{
    data4 <- data5[,-4]  
  }
  #colnames(data4) <- str_replace_all(colnames(data4),"--","\\+") #修改表头中“--”为“+”
  write.table(data4,file=paste(datapath,"data.txt",sep = "/"),row.names=F,quote=F,sep="\t")
  if (GroupNum == 2) {
    datadiff <- data5[data5$VIP>1&data5$"P-value"<0.05,]##########################################################################shenxia revise###
    datadiff <- datadiff[!is.na(datadiff$LipidIon),-c(4:6)]
  }else{
    datadiff <- data5[data5$"P-value"<0.05,]
    datadiff <- datadiff[!is.na(datadiff$LipidIon),-4] 
  }
  diff <- datadiff


#  if (nrow(diff) == 0){
     ##### pfliu
     ##### Bug: 20210626 - 01
     ##### 如果不存在显著差异的脂质分子，则不进行后续分析
#     cat("无显著差异分析，（VIP>1 AND P-VALUE < 0.05）\n")
#     cat("无显著差异分析，（VIP>1 AND P-VALUE < 0.05）\n", file= paste(datapath,"备注.txt",sep = ""),sep = "")
#     q(status = -1)
#  }
  ##### End-Bug:20210626 - 01

  #colnames(datadiff1) <- str_replace_all(colnames(datadiff1),"--","\\+") #修改表头中“--”为“+”
  write.table(diff,file=paste(datapath,"diff.txt",sep = "/"),row.names=F,quote=F,sep="\t")
  if (GroupNum == 2) { #多组比较不做火山图
    datadiff1 <- data5[data5$"Fold.Change">1.5&data5$"P-value"<0.05|data5$"Fold.Change"< (1/1.5)&data5$"P-value"<0.05,]
    voldiff <- datadiff1[!is.na(datadiff1$LipidIon),-c(4:6)]
    datadiff1 <- data5[data5$"Fold.Change">1.5&data5$"P-value"<0.05|data5$"Fold.Change"< (1/1.5)&data5$"P-value"<0.05,]
    voldiff <- datadiff1[!is.na(datadiff1$LipidIon),-c(4:6)]
    #colnames(voldiff) <- str_replace_all(colnames(voldiff),"--","\\+") #修改表头中“--”为“+”
    write.table(voldiff,file=paste(datapath,"voldiff.txt",sep = "/"),row.names=F,quote=F,sep="\t")
  }
  #data <- read.table(paste(datapath,"data.txt",sep = "\\"),sep="\t",header=TRUE,check.names=F,stringsAsFactors = T)
  data <- data4
  #data$Class <- as.factor(data$Class)
  DATA <- data

  # *******************************************************************************************************************
  # 02. Lipids_Stat
  # 按lipid classes分别统计各class鉴定到的species(LipidGroup)个数
  # *******************************************************************************************************************
  if (w == 1){ #仅对第一组绘制统计图
    Stats <- c()
    for (i in 1:length(levels(DATA$Class))){
      ClassData <- ExtractClasses(DATA,levels(DATA$Class)[i])
      Stats<-c(Stats,length(ClassData[,1]))
    }
    names(Stats) <- levels(DATA$Class)
    
    stat_path <- paste(path,"02. Lipids_Stat/",sep="")
    dir.create(stat_path,recursive = T)
    
    pdf(file = paste(stat_path,"LipidNumber.pdf",sep=""),width = 10,height = 6)
    plot1 <- dev.cur()   #记录pdf设备
    png(filename = paste(stat_path,"LipidNumber.png",sep=""),width = 25,height = 18,units ="cm",res=300)
    dev.control("enable")
    par(mar=c(8, 4, 4, 3)+0.1,font.lab=2,font.axis=1,cex.lab=1.5,cex.axis=1.2,las=2,xpd=TRUE)
    bar <- barplot(Stats,names.arg=NULL,beside=TRUE,horiz=FALSE,col="black",ylab="Lipid number",ylim=c(0,max(Stats,na.rm=TRUE)*1.2))
    text(bar,Stats+10,Stats,cex=1)
    dev.copy(which= plot1)   #记录pdf设备  #复制来自png设备的图片到pdf
    dev.off()
    dev.off()
  }
  # ******************************************************************************************************************* 
  # 03. Lipid Composition Analysis
  # 脂质分子的动态分布范围ggplot2::scale_x_log10()  目前只支持两样本
  # *******************************************************************************************************************
  dynamicDATA <- DATA[,c(1,4:ncol(DATA))]
  groupsample <- rownames(t(DATA[,4:ncol(DATA)]))
  match_sample <- match(groupsample,inputname[,1])
  groupinfo <- inputname[match_sample,]
  Compo_path <- paste(path,"03. Lipid Composition Analysis/",sheetnames[w],"/",sep="")
  dir.create(Compo_path,recursive = T)
  #自定义函数，计算行均值
  rowMean_auto <- function(gname,dataframe1){
    group_names <- as.vector(gname)
    sample_data <- sapply(group_names, function(x){
      #dplyr::select(dataframe1, starts_with(x)) %>% rowMeans(na.rm=TRUE)
      dplyr::select(dataframe1, as.vector(inputname[which(inputname$group ==x),1])) %>% rowMeans(na.rm=TRUE)
    }) 
  }
  
  sample_data <- rowMean_auto(tab,dynamicDATA)
  sample_data <- data.frame(LipidIon = dynamicDATA$LipidIon, sample_data, check.names = F)  
  write.table(sample_data,paste(Compo_path,"dynamicplot.xls",sep=""),sep="\t",na="",row.names=FALSE, col.names = TRUE)
  matrix_data <- c(1:4)
  for (i in 1:(ncol(sample_data)-1)){
    sample_data_i <-  data.frame(numb = c(1:nrow(sample_data)),sample_data[order(sample_data[,i+1]),c(1,i+1)], check.names = F)
    for (j in 1:nrow(sample_data)) {
      if (sample_data_i$numb[j] %in% c(2:(nrow(sample_data_i)-1)))
        sample_data_i$LipidIon[j] <- "NA"
    }
    matrix_data_i <- melt(sample_data_i, id = c("numb","LipidIon"),variable.name = "group", value.name = "value")
    matrix_data <- rbind(matrix_data, matrix_data_i)
  }
  matrix_data <- matrix_data[2:nrow(matrix_data),]
  matrix_data$group <- factor(matrix_data$group,levels = tab)
  if (GroupNum ==2) {
    dy_col <- c("black","red")
  }else{
    dy_col <- colpalette(GroupNum)     
  }
  print("===============p1=====================")
  p1 <- ggplot(matrix_data, aes(x = numb, y = value, colour= group))+
    geom_point(shape = 19) +
    scale_colour_manual(values = dy_col) +
    scale_y_log10()+
    # scale_x_continuous(trans= log2_trans(),
    #                    breaks = trans_breaks("log2",function(x) 2^x),
    #                    labels = trans_format("log2",math_format(2.x)))+
    scale_x_continuous(trans= log2_trans(),
                       breaks = trans_breaks("log2",function(x) 2^x))+
    
    theme_bw() + 
    theme(panel.grid=element_blank(),
          panel.border=element_blank(), 
          axis.line=element_line(size=0.4,colour="black"),
          axis.text.x=element_text(colour="black",size = 10), 
          axis.text.y=element_text(colour="black",size = 10), 
          axis.title.x=element_text(size = 12),
          axis.title.y=element_text(size = 12),
          plot.margin = unit(c(1,1,1,1),"cm")
          #plot.title = element_text(size = 11, hjust=0.5),
          #legend.position = c(0.05,1),legend.justification = c(0,1)
          #legend.text = element_text(size = 7),
          #legend.key.size = unit(0.5,"cm")
    )+
    #labs(title = "dynamic")+      
    ylab(yname) +
    xlab("Lipids") +
    guides(colour = guide_legend(title = NULL)) +
    geom_text_repel(aes(label = LipidIon), box.padding = unit(0.3, "lines"), point.padding = unit(0.4, "lines"), 
                    show.legend = F, size = 3.5, min.segment.length = unit(0.1, "lines"))
  ggsave(file = paste(Compo_path,"dynamicplot.png",sep=""),p1,width = 20, height = 12, units = "cm",dpi=300)  #输出
  ggsave(file = paste(Compo_path,"dynamicplot.pdf",sep=""),p1,width = 20, height = 12)  #输出
  # 4)判断是否有两组至少两个通道有值
  # *******************************************************************************************************************
  pan<-function(x){
    num<-length(x)-sum(is.na(x))
    if(num>=2){
      return(na.omit(x))
    }else{
      return(na.omit(x))
    }
  }
  # 5)计算oneway anova p-value
  # *******************************************************************************************************************
  oneway_pvalue <- function(tmpexpr = tmpexpr,tab = tab){
    #log_tmprawdata <- log2(tmpexpr) 
    log_tmprawdata <- tmpexpr  #绘图用的oneway不取log
    pvalue<-c()
    for (k in 1:nrow(tmpexpr)) {
      num<-0
      x<-c()
      A<-c()
      
      for (j in 1:length(tab)) {
        sample <- tab[j]
        #sample_data <- log_tmprawdata[,grep(paste("^",sample,"-\\d+$",sep=""),colnames(log_tmprawdata),perl=TRUE)][k,]
        sample_data <- log_tmprawdata[,as.vector(inputname[which(inputname$group ==sample),1])][k,]
        gp<-pan(as.numeric(sample_data))
        if(length(gp)>=2){
          num=num+1
          x<-c(x,gp)
          A<-c(A,rep(j,length(gp)))
        }
      }
      
      if(num>=2){
        A<-factor(A)
        lamp<-data.frame(x,A)
        lamp.acv<-aov(x~A,data = lamp)
        a <- summary(lamp.acv)
        pvalue[k]<-a[[1]]$`Pr(>F)`[1]
        #oneway.test(x~A, data = lamp, var.equal = F)$p.value  #方差非齐时  
      }else{
        pvalue[k]<-1
      }
      
    }
    return(pvalue)
  } 
  
  # ******************************************************************************************************************* 
  # 04. Lipid Concentration Analysis/Total Lipids
  # lipid 总量定量
  # *******************************************************************************************************************  
  total_path <- paste(path,"04. Lipid Concentration Analysis/Total Lipids/",sheetnames[w],"/",sep="")
  dir.create(total_path,recursive = T)
  all_data <- DATA[,-c(1:3)]
  
  colnames(all_data) <- str_replace_all(colnames(all_data),"\\.","-")
  sum_data <- as.data.frame(t(apply(all_data,2,sum,na.rm =TRUE)))
  
  #outputdata
  if (GroupNum == 2) {
    #sample_names <- as.factor(sub("-\\d+$","",names(sum_data),perl=TRUE)) 
    #p_of_sum <- t.test(as.numeric(sum_data) ~ sample_names,var.equal=TRUE)$p.value
    p_of_sum <- t.test(sum_data[1,as.vector(inputname[which(inputname$group == tab[1]),1])],sum_data[1,as.vector(inputname[which(inputname$group == tab[2]),1])],alternative ="two.sided",var.equal=TRUE)$p.value
    total_col <- col2(2)
  }else{
    p_of_sum <- oneway_pvalue(tmpexpr = sum_data,tab = tab)  
    total_col <- colpalette(GroupNum)     
  }
  out_allsum <- data.frame(sum_data,pvalue = p_of_sum,check.names = FALSE)
  colnames(out_allsum) <- str_replace_all(colnames(out_allsum),"\\.","-")
  write.table(out_allsum,paste(total_path,"all_lipid.xls",sep=""),sep="\t",na="",row.names=FALSE, col.names = TRUE) 
  
  #sum_data <- data.frame(t(sum_data), group = gsub('-\\d+$',"",names(sum_data)), check.names = F)
  sum_data <- data.frame(t(sum_data), group =  groupinfo$group, check.names = F)
  
  dat <- melt(sum_data, id = c("group"), variable.name = "name", value.name = "value") 
  dat$group = factor(dat$group,levels= tab)
  print("===============p2=====================")
  p2 <- ggplot(dat, aes(x = group, y = value,fill=group)) +
    #geom_bar(stat = "summary", fun.y = mean, position = position_dodge(0.4),width=0.4) +
    geom_bar(stat = "summary", fun = mean, position = position_dodge(0.4),width=0.4) +
    scale_fill_manual(values= total_col)+
    stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",width = 0.2,position=position_dodge(width = 0.4))+
    theme_bw()+
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          panel.border=element_rect(colour = "black", fill = NA),  #边框
          axis.line=element_line(size=0.2),
          axis.text.x=element_text(colour="black",size = 10, hjust = 0.5,vjust = 1),
          axis.text.y=element_text(colour="black",size = 10),
          axis.title.x=element_blank(),
          axis.title.y=element_text(size = 13,face="bold"))+
    #plot.title = element_text(size = 11, hjust=0.5,face="bold",family ="RMN"),
    #legend.title = element_blank())+
    #legend.position = c(0.9,0.85))+  #取消total_legend,每个柱子代表一个分组，无必要
    labs(x= "",y =yname)+
    guides(fill = FALSE)
  if (GroupNum == 2){
    p2 <- p2+#标记P值
      #stat_compare_means(aes(label =..p.format..),method = "t.test", method.args = list(var.equal = TRUE),label.x.npc = "center")+
      stat_compare_means(aes(group=group),label = "p.signif",bracket.size=0.5,method = "t.test",method.args = list(var.equal = TRUE),label.x.npc = "center",symnum.args =list(cutpoints = c(0, 0.01, 0.05, 1), symbols = c("**", "*", " ")))
  }else{
    p2 <- p2+#标记P值
      #stat_compare_means(aes(label =..p.format..),method = "anova",label.x.npc = "center")
      stat_compare_means(label = "p.signif",bracket.size=0.5,method = "anova",label.x.npc = "center",symnum.args =list(cutpoints = c(0, 0.01, 0.05, 1), symbols = c("**", "*", " ")))
  }
  
  ggsave(filename = paste(total_path,"total_lipid.png",sep=""),p2, device = "png",  width = 16, height = 16, units = "cm", dpi = 300)
  ggsave(filename = paste(total_path,"total_lipid.pdf",sep=""),p2, device = "pdf",  width = 8, height = 8)
  # ******************************************************************************************************************* 
  # 04. Lipid Concentration Analysis/Class
  # 每个lipid classes水平定量比较,绘制ErrorBar+P值
  # *******************************************************************************************************************  
  Class_path <- paste(path,"04. Lipid Concentration Analysis/Class/",sheetnames[w],"/",sep="")
  dir.create(Class_path,recursive = T)
  
  tmpdata1 <- DATA[,3:ncol(DATA)]
  tmpdata2 <- as.data.frame(apply(tmpdata1[,c(2:ncol(tmpdata1))],2,function(x){tapply(x,tmpdata1$Class,sum,na.rm = TRUE)}))#tapply应用
  #tmpdata2 <- ddply(tmpdata1,.(Class),function(x){apply(x[,-1],2,sum,na.rm = TRUE)}) #ddply应用
  #输出数据表,计算截断图数据
  Class_bar <- tmpdata2 
  Class_mean <- as.data.frame(rowMean_auto(tab,Class_bar))
  
  colnames(Class_mean) <- paste("Mean_",colnames(Class_mean),sep = "")

  group_names <- as.vector(tab)
  Class_sd <- sapply(group_names, function(x){
    #dplyr::select(Class_bar, starts_with(x)) %>% rowSds(na.rm=TRUE)
    dplyr::select(Class_bar, as.vector(inputname[which(inputname$group ==x),1])) %>% genefilter::rowSds(na.rm=TRUE)
  })
  colnames(Class_sd) <- paste("Sd_",colnames(Class_sd),sep = "")
  gap_data <- data.frame(Class_mean,Class_sd)
  
  #计算FC P数据
  if (GroupNum == 2){
    Class_bar_pfc <- Differential(Class_bar,tab)
    lipidclass <- cbind(Class_bar_pfc,Class_mean,Class_sd)
    lipidclass_out <- data.frame(class = rownames(Class_bar_pfc),Class_bar_pfc,Class_mean,Class_sd,check.names = FALSE)
  }else{
    Class_bar_pfc <- oneway_pvalue(tmpexpr = Class_bar,tab = tab)  
    lipidclass <-  data.frame(Class_bar,pvalue =Class_bar_pfc,Class_mean,Class_sd)
    lipidclass_out <- data.frame(class = rownames(Class_bar),Class_bar,pvalue=Class_bar_pfc,Class_mean,Class_sd,check.names = FALSE)
  }
  #colnames(lipidclass_out) <- str_replace_all(colnames(lipidclass_out),"\\.","-")
  write.table(lipidclass_out ,file=paste(Class_path,"LipidClass.xls",sep=""),sep="\t",na="",row.names=FALSE, col.names = TRUE) 
  
  for (m in 1:nrow(Class_bar)){
    name <- rownames(Class_bar)[m]
    Class_m <- Class_bar[m,]
    plot_data <- as.data.frame(t(Class_m),stringsAsFactors = FALSE) 
    #df3 <- data.frame(plot_data, group = gsub('-\\d+$',"",rownames(plot_data)), check.names = F)
    df3 <- data.frame(plot_data, group = groupinfo$group, check.names = F)
    df3 <- melt(df3, id = c("group"), variable.name = "name", value.name = "value") 
    df3$group <- factor(df3$group,levels = tab)
    print("===============p3=====================")
    p3 <- ggplot(df3, aes(x = group, y = value,fill=group)) +
      #geom_bar(stat = "summary", fun.y = mean, position = position_dodge(0.4),width=0.4) +
      geom_bar(stat = "summary", fun = mean, position = position_dodge(0.4),width=0.4) +
      scale_fill_manual(values=total_col)+
      stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",width = 0.2,position=position_dodge(width = 0.4))+
      theme_bw()+
      theme(panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            panel.border=element_rect(colour = "black", fill = NA),  #边框
            axis.line=element_line(size=0.2),
            axis.text.x=element_text(colour="black",size = 10, hjust = 0.5,vjust = 1),
            axis.text.y=element_text(colour="black",size = 10),
            axis.title.x=element_blank(),
            axis.title.y=element_text(size = 13,face="bold"),
            plot.title = element_text(size = 15, hjust=0.5,face="bold"))+
      #legend.title = element_blank(),
      #legend.position = c(0.9,0.85))+
      labs(x= "",y =yname,title = name) +
      guides(fill = FALSE)
    if (GroupNum == 2){
      p3 <- p3+#标记P值
        #标记P值
        #stat_compare_means(aes(label =..p.format..),method = "t.test", method.args = list(var.equal = TRUE),label.x.npc = "center")
        #标记是否显著
        stat_compare_means(aes(group=group),label = "p.signif",bracket.size=0.5,method = "t.test",method.args = list(var.equal = TRUE),label.x.npc = "center",symnum.args =list(cutpoints = c(0, 0.01, 0.05, 1), symbols = c("**", "*", " ")))
    }else{
      p3 <- p3+#标记P值
        #stat_compare_means(aes(label =..p.format..),method = "anova",label.x.npc = "center")
        stat_compare_means(label = "p.signif",bracket.size=0.5,method = "anova",label.x.npc = "center",symnum.args =list(cutpoints = c(0, 0.01, 0.05, 1), symbols = c("**", "*", " ")))
    }  
    ggsave(filename = paste(Class_path ,name,"_ErrorBar.png",sep=""),p3, device = "png",  width = 16, height = 16, units = "cm", dpi = 300)
    ggsave(filename = paste(Class_path ,name,"_ErrorBar.pdf",sep=""),p3, device = "pdf",  width = 8, height = 8)
    
  }
  # ******************************************************************************************************************* 
  # 04. Lipid Concentration Analysis/Class 截断图
  # 所有lipid classes水平定量比较,绘制ErrorBar+P值,截断 (该class内所有species(Lipidion)的peak area sum/total peak area（sample）%)
  # *******************************************************************************************************************   
  # barplot_data <- tmpdata2  
  # tdata <- data.frame(as.data.frame(t(barplot_data)) , group = gsub('-\\d+$',"",rownames(t(barplot_data))), check.names = F)
  # df4 <- melt(tdata, id = c("group"), measure = c(1:(length(colnames(tdata))-1)),variable.name = "class", value.name = "value") 
  # df4$group = factor(df4$group,levels = tab) 
  # 
  # p4 <- ggplot(df4, aes(x = class, y = value,fill=group)) +
  #   geom_bar(stat = "summary", fun.y = mean, position = position_dodge(),width=0.8) +
  #   scale_fill_manual(values=c("#2b4490", "#7bbfea"))+
  #   #scale_color_manual(values = c("#00BFFF", "#FF3E96"))+
  #   stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",width = 0.3,position = position_dodge( .8))+
  #   stat_compare_means(aes(label =..p.signif..),method = "t.test", method.args = list(var.equal = TRUE),symnum.args =list(cutpoints = c(0, 0.01, 0.05, 1), symbols = c("**", "*", " ")))+
  #   theme_bw() +
  #   theme(panel.grid.minor = element_blank(),
  #         panel.grid.major = element_blank(),
  #         axis.text.x = element_text(angle =45,size = 8, vjust = 1,hjust = 1),
  #         axis.text.y = element_text(size = 8,face = "italic"),
  #         axis.title.x=element_text(size = 9,margin = margin(c(10,0,0,0))),
  #         axis.title.y=element_text(size = 9,margin = margin(c(0,15,0,0))),
  #         plot.margin = unit(c(2,1,1.5,1.5),"lines"),
  #         legend.margin = margin(c(0,0,0,15)),
  #         legend.key.height = unit(0.2,"cm"),
  #         legend.key.width = unit(0.25,"cm"),
  #         legend.text = element_text(size = 7.8),
  #         legend.title = element_text(size = 9),
  #         legend.position = c(0.012,0.9))+
  #   labs(x= "",y =yname)+
  #   #facet_grid(.~value,scales = "free")
  #   guides(fill=FALSE)
  # ggsave(filename = paste(Class_path,"allclass_lipid.png",sep=""), p4, device = "png", width = nrow(barplot_data)*1.5, height = 10, units = "cm", dpi = 300)
  # ggsave(filename = paste(Class_path,"allclass_lipid.pdf",sep=""), p4, device = "pdf", width = nrow(barplot_data)*0.75, height = 4)
  # 
  #方法2自定义截断函数
  gap.barplot <- function(df, y.cols = 1:ncol(df), sd.cols = NULL, btm = NULL,
                          top = NULL, min.range = 10, max.fold = 5, ratio = 1, gap.width = 1, brk.type = "normal",
                          brk.bg = "white", brk.srt = 135, brk.size = 1, brk.col = "black", brk.lwd = 1,
                          cex.error = 1, ...) {
    if (missing(df))
      stop("No data provided.")
    if (is.numeric(y.cols))
      ycol <- y.cols else ycol <- colnames(df) == y.cols
      if (!is.null(sd.cols))
        if (is.numeric(sd.cols))
          scol <- sd.cols else scol <- colnames(df) == sd.cols
          ## Arrange data
          opts <- options()
          options(warn = -1)
          y <- t(df[, ycol])
          #colnames(y) <- NULL
          if (missing(sd.cols))
            sdx <- 0 else sdx <- t(df[, scol])
          sdu <- y + sdx
          sdd <- y - sdx
          ylim <- c(0, max(sdu) * 1.2)
          ## 如果没有设置btm或top，自动计算
          if (is.null(btm) | is.null(top)) {
            autox <- .auto.breaks(dt = sdu, min.range = min.range, max.fold = max.fold) #dt= sdu
            if (autox$flag) {
              btm <- autox$btm
              top <- autox$top
            } else {
              xx <- barplot(y, beside = TRUE, ylim = ylim, ...)
              if (!missing(sd.cols))
                errorbar(xx, y, sdu - y, horiz = FALSE, cex = cex.error)
              box()
              return(invisible(xx))
            }
          }
          ## Set up virtual y limits
          halflen <- btm - ylim[1]
          xlen <- halflen * 0.1 * gap.width
          v_tps1 <- btm + xlen  # virtual top positions
          v_tps2 <- v_tps1 + halflen * ratio
          v_ylim <- c(ylim[1], v_tps2)
          r_tps1 <- top  # real top positions
          r_tps2 <- ylim[2]
          ## Rescale data
          lmx <- summary(lm(c(v_tps1, v_tps2) ~ c(r_tps1, r_tps2)))
          lmx <- lmx$coefficients
          sel1 <- y > top
          sel2 <- y >= btm & y <= top
          y[sel1] <- y[sel1] * lmx[2] + lmx[1]
          y[sel2] <- btm + xlen/2
          sel1 <- sdd > top
          sel2 <- sdd >= btm & sdd <= top
          sdd[sel1] <- sdd[sel1] * lmx[2] + lmx[1]
          sdd[sel2] <- btm + xlen/2
          sel1 <- sdu > top
          sel2 <- sdu >= btm & sdu <= top
          sdu[sel1] <- sdu[sel1] * lmx[2] + lmx[1]
          sdu[sel2] <- btm + xlen/2
          ## bar plot
          xx <- barplot(y, beside = TRUE, ylim = v_ylim,axes = FALSE, names.arg = NULL,ylab = yname,las =2,legend.text = colnames(df[,1:(ncol(df)*1/2)]),args.legend = list(x = "topright",horiz=FALSE,cex=1,bty="n"),
                        ...)
          ## error bars
          if (!missing(sd.cols))
            errorbar(xx, y, sdu - y, horiz = FALSE, cex = cex.error)
          ## Real ticks and labels
          brks1 <- pretty(seq(0, btm, length = 10), n = 4)
          brks1 <- brks1[brks1 >= 0 & brks1 < btm]
          brks2 <- pretty(seq(top, r_tps2, length = 10), n = 4)
          brks2 <- brks2[brks2 > top & brks2 <= r_tps2]
          labx <- c(brks1, brks2)
          ## Virtual ticks
          brks <- c(brks1, brks2 * lmx[2] + lmx[1])
          axis(2, at = brks, labels = labx,las=1)
          box()
          ## break marks
          pos <- par("usr")
          xyratio <- (pos[2] - pos[1])/(pos[4] - pos[3])
          xlen <- (pos[2] - pos[1])/50 * brk.size
          px1 <- pos[1] - xlen
          px2 <- pos[1] + xlen
          px3 <- pos[2] - xlen
          px4 <- pos[2] + xlen
          py1 <- btm
          py2 <- v_tps1
          rect(px1, py1, px4, py2, col = brk.bg, xpd = TRUE, border = brk.bg)
          x1 <- c(px1, px1, px3, px3)
          x2 <- c(px2, px2, px4, px4)
          y1 <- c(py1, py2, py1, py2)
          y2 <- c(py1, py2, py1, py2)
          px <- .xy.adjust(x1, x2, y1, y2, xlen, xyratio, angle = brk.srt * pi/90)
          if (brk.type == "zigzag") {
            x1 <- c(x1, px1, px3)
            x2 <- c(x2, px2, px4)
            if (brk.srt > 90) {
              y1 <- c(y1, py2, py2)
              y2 <- c(y2, py1, py1)
            } else {
              y1 <- c(y1, py1, py1)
              y2 <- c(y2, py2, py2)
            }
          }
          if (brk.type == "zigzag") {
            px$x1 <- c(pos[1], px2, px1, pos[2], px4, px3)
            px$x2 <- c(px2, px1, pos[1], px4, px3, pos[2])
            mm <- (v_tps1 - btm)/3
            px$y1 <- rep(c(v_tps1, v_tps1 - mm, v_tps1 - 2 * mm), 2)
            px$y2 <- rep(c(v_tps1 - mm, v_tps1 - 2 * mm, btm), 2)
          }
          par(xpd = TRUE)
          segments(px$x1, px$y1, px$x2, px$y2, lty = 1, col = brk.col, lwd = brk.lwd)
          options(opts)
          par(xpd = FALSE)
          invisible(xx)
  }
  ## 绘制误差线的函数
  errorbar <- function(x, y, sd.lwr, sd.upr, horiz = FALSE, cex = 1, ...) {
    if (missing(sd.lwr) & missing(sd.upr))
      return(NULL)
    if (missing(sd.upr))
      sd.upr <- sd.lwr
    if (missing(sd.lwr))
      sd.lwr <- sd.upr
    if (!horiz) {
      arrows(x, y, y1 = y - sd.lwr, length = 0.1 * cex, angle = 90, ...)
      arrows(x, y, y1 = y + sd.upr, length = 0.1 * cex, angle = 90, ...)
    } else {
      arrows(y, x, x1 = y - sd.lwr, length = 0.1 * cex, angle = 90, ...)
      arrows(y, x, x1 = y + sd.upr, length = 0.1 * cex, angle = 90, ...)
    }
  }
  .xy.adjust <- function(x1, x2, y1, y2, xlen, xyratio, angle) {
    xx1 <- x1 - xlen * cos(angle)
    yy1 <- y1 + xlen * sin(angle)/xyratio
    xx2 <- x2 + xlen * cos(angle)
    yy2 <- y2 - xlen * sin(angle)/xyratio
    return(list(x1 = xx1, x2 = xx2, y1 = yy1, y2 = yy2))
  }
  ## 自动计算断点位置的函数
  .auto.breaks <- function(dt, min.range, max.fold) {
    datax <- sort(as.vector(dt))
    flags <- FALSE
    btm <- top <- NULL
    if (max(datax)/min(datax) < min.range)
      return(list(flag = flags, btm = btm, top = top))
    m <- max(datax)
    btm <- datax[2]
    i <- 3
    while (m/datax[i] > max.fold) {
      btm <- datax[i]
      flags <- TRUE
      i <- i + 1
    }
    if (flags) {
      btm <- btm + 0.05 * btm
      x <- 2
      top <- datax[i] * (x - 1)/x
      while (top < btm) {
        x <- x + 1
        top <- datax[i] * (x - 1)/x
        if (x > 100) {
          flags <- FALSE
          break
        }
      }
    }
    return(list(flag = flags, btm = btm, top = top))
  }
  
  colnames(gap_data)[1:GroupNum] <- tab
  # summary <- summary(lipidclass[,ncol(lipidclass)-3], na.rm =T)
  # gap1 <- lipidclass[lipidclass[,ncol(lipidclass)-3] <summary[5],][,1:(ncol(lipidclass)-4)]
  # gap2 <- lipidclass[lipidclass[,ncol(lipidclass)-3] >=summary[5],][,1:(ncol(lipidclass)-4)]  
  summary <- summary(lipidclass[,ncol(lipidclass)-ncol(gap_data)+1], na.rm =T)
  gap1 <- lipidclass[lipidclass[,ncol(lipidclass)-ncol(gap_data)+1] < summary[5],][,1:(ncol(lipidclass)-ncol(gap_data))]
  gap2 <- lipidclass[lipidclass[,ncol(lipidclass)-ncol(gap_data)+1] >=summary[5],][,1:(ncol(lipidclass)-ncol(gap_data))]  
  gap_data1 <- gap_data[rownames(gap_data) %in% rownames(gap1),]
  gap_data2 <- gap_data[rownames(gap_data) %in% rownames(gap2),]
  #自动计算截断区间
  #pic1 with gap_data1
  if (GroupNum ==2){
    gap_col <- c("#2b4490", "#7bbfea") 
  } else{
    gap_col <- colpalette(GroupNum)
  }
  
  pdf(paste(Class_path,'allclass_lipid.GAP1.pdf',sep = ""), width = 18, height = 8)
  plot.gap1 <- dev.cur()   #记录pdf设备
  png(paste(Class_path,'allclass_lipid.GAP1.png',sep = ""), width = 35, height = 17,units = "cm",res = 300)
  dev.control("enable")
  par(mar=c(8, 8, 4, 3)+0.1,xpd=FALSE,mgp =c(4,1,0))
  gap.barplot(gap_data1,y.cols = 1:GroupNum, sd.cols = (1+GroupNum):ncol(gap_data),col = gap_col, brk.type = "normal",
              brk.size = 0.5, brk.lwd = 1.5,min.range= 5,max.fold = 8, ratio = 3, cex.error = 0.3) #btm= 2.5,top = 4手动设置截断区间
  dev.copy(which= plot.gap1)   #记录pdf设备  #复制来自png设备的图片到pdf
  dev.off()
  dev.off()
  
  #pic2 with gap_data2
  pdf(paste(Class_path,'allclass_lipid.GAP2.pdf',sep = ""), width = 18, height = 8)
  plot.gap2 <- dev.cur()   #记录pdf设备
  png(paste(Class_path,'allclass_lipid.GAP2.png',sep = ""), width = 35, height = 17,units = "cm",res = 300)
  dev.control("enable")
  par(mar=c(8, 8, 4, 3)+0.1,xpd=FALSE,mgp =c(4,1,0))
  gap.barplot(gap_data2, y.cols = 1:(ncol(gap_data)*1/2), sd.cols = (1+ncol(gap_data)*1/2):ncol(gap_data), col = gap_col, brk.type = "normal",
              brk.size = 0.5, brk.lwd = 1.5,min.range= 8,max.fold = 5, ratio = 3, cex.error = 0.3)  
  dev.copy(which= plot.gap2)  
  dev.off()
  dev.off()
  # ******************************************************************************************************************* 
  # 03. Lipid Composition Analysis(基于04数据绘制环形图)
  # *******************************************************************************************************************
  for( i in 1:GroupNum){
    pie_data <- lipidclass_out[,c(1,(ncol(lipidclass_out)-2*GroupNum+i))]
    colnames(pie_data)[2] <- "Mean_group"  
    pie_data <- pie_data[order(pie_data$Mean_group, decreasing = TRUE),] # 用 order() 让数据框的数据按 A 列数据从大到小排序
    myLabel <- as.vector(pie_data$class) # 转成向量，否则图例的标签可能与实际顺序不一致
    pie_data$fraction = pie_data$Mean_group / sum(pie_data$Mean_group,na.rm = T)
    group_Label = paste(myLabel, "(", round(pie_data$fraction * 100, 3), "%)", sep = "")   ## 用 round() 对结果保留两位小数
    pie_data$ymax = cumsum(pie_data$fraction)
    pie_data$ymin = c(0, head(pie_data$ymax, n = -1))
    print("===============p5=====================")
    p5<- ggplot(pie_data, aes( ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = class)) +   #
      #scale_fill_manual(values = c(length(myLabel1)))+
      #geom_bar(stat = "identity", width = 0.2) +    ## width >= 1 时中心的杂点将消失 
      geom_rect(colour = "grey30")+
      coord_polar(theta = "y")+   ## 把柱状图折叠成饼图（极坐标）
      xlim(c(0, 5)) +
      scale_fill_discrete(breaks = pie_data$class, labels = group_Label)+ ## 将原来的图例标签换成现在的myLabel
      theme_bw() +
      theme(panel.grid=element_blank(),     ## 去掉白色外框
            panel.border=element_blank(),   ## 去掉最外层的正方形边框
            axis.text=element_blank(),      ## 把图旁边的标签去掉
            axis.ticks=element_blank(),     ## 去掉左上角的坐标刻度线
            plot.margin = unit(c(2,1,1.5,1.5),"lines"),
            legend.margin = margin(c(0,0,0,15)),
            legend.key.height = unit(0.2,"cm"),
            legend.key.width = unit(0.25,"cm"),
            legend.text= element_text(face="bold", color="black", size=8),
            legend.title = element_blank(), legend.position = "right") + ## 将图例标题设为空，并把土方放在上方
      labs(x = "", y = "", title = "")+
      #geom_text(aes(x = 4, y = ((ymin+ymax)/2), label = tab[1])) +  #Label标在图上
      geom_text(aes(x = 0,y=0), label =  tab[i]) +
      guides(fill = guide_legend(ncol = 1,lineheight=0.1,reverse = T))
    ggsave(filename = paste(Compo_path,"pie_","(",tab[i],")",".png",sep=""), p5, device = "png", width = 16, height = 16, units = "cm", dpi = 300)
    ggsave(filename = paste(Compo_path,"pie_","(",tab[i],")",".pdf",sep=""), p5, device = "pdf", width = 8, height = 8)  
  }
  # pie_data_out <- merge(pie_data1,pie_data2,by =c( "class","Mean_group1","Mean_group2"))[,c(1:4,7)]
  # colnames(pie_data_out)[2:5] <- c(paste("Mean_",tab,sep = ""),paste("fraction_",tab,sep = ""))
  # write.table(pie_data_out ,file=paste(Compo_path,"pie_data.xls",sep=""),sep="\t",na="",row.names=FALSE, col.names = TRUE) 
  
  # ******************************************************************************************************************* 
  # 05. Lipid Chain Length Analysis
  # *******************************************************************************************************************  
  if (GroupNum == 2){
    chain_col <- c("#faa755", "#aa2116")
  }else{
    chain_col <- colpalette(GroupNum)  
  }
  Chain_path <- paste(path,"05. Lipid Chain Length Analysis/",sheetnames[w],"/",sep="")
  dir.create(Chain_path,recursive = T) 
  draw_cc <- function(DATA,class){
    name <- class
    ClassData <- ExtractClasses_1(DATA,class)
    ClassData$carbon <- sub("\\w+[(]","",ClassData$molecular,perl=TRUE)
    ClassData$carbon <-sub("[:].+","", ClassData$carbon ,perl=TRUE)  
    ClassData$carbon <- as.numeric(sub("\\D","", ClassData$carbon ,perl=TRUE)) 
    ClassData$carbon  <- as.factor(as.vector(ClassData$carbon))
    
    cc_data <- ddply(ClassData,.(carbon),function(x){apply(x[,c(1:(ncol(x)-3))],2,sum,na.rm = TRUE)}) #ddply
    modi <- function(cc_data) {
      rownames(cc_data)<- cc_data[,1]
      cc_data <- cc_data[,-c(1)]
      cc_data <- as.data.frame(t(cc_data),stringsAsFactors = FALSE)  
    }
    cc_data <- modi(cc_data)
    cc_data_out <- as.data.frame(t(cc_data))
    cc_data_out$carbon <-row.names(cc_data_out)
    write.table(cc_data_out,file=paste(Chain_path,name,"_Chain_data.xls",sep=""),sep="\t",na="",row.names=FALSE, col.names = TRUE) 
    
    #Class_cc<- data.frame(cc_data, group = gsub('-\\d+$',"",rownames(cc_data)), check.names = F)
    Class_cc<- data.frame(cc_data, group = groupinfo$group, check.names = F)
    df9 <- melt(Class_cc, id = c("group"), measure = c(1:(length(colnames(Class_cc))-1)), variable.name = "chain", value.name = "value") 
    df9$group <- factor(df9$group,levels = tab)
    #df9$chain <- as.numeric(as.vector(df9$chain))
    if(ncol(Class_cc)<9) {
      awidth <- 18
      labelsize <- 5
    }else if(ncol(Class_cc)< 90) {
      awidth <- 2*ncol(Class_cc) 
      labelsize <- 13 
    }else if (ncol(Class_cc) < 120){
      awidth <- 2*ncol(Class_cc) 
      labelsize <-  10
    } else{
      awidth <- 200
      labelsize <- 9
    }
    print("===============p9=====================")
    p9 <- ggplot(df9, aes(x = chain, y = value,fill=group)) +
      #geom_bar(stat = "summary", fun.y = mean, position = position_dodge(0.4),width=0.4) +
      geom_bar(stat = "summary", fun = mean, position = position_dodge(0.4),width=0.4) +
      scale_fill_manual(values=chain_col)+
      stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",width = 0.2,position=position_dodge(width = 0.4))+
      theme_bw()+
      theme(panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            panel.border=element_rect(colour = "black", fill = NA),  #边框
            axis.line=element_line(size=0.2),
            axis.text.x=element_text(angle = 45,colour="black",size = labelsize, hjust = 1,vjust = 1),
            axis.text.y=element_text(colour="black",size = labelsize),
            axis.title.x=element_blank(),
            axis.title.y=element_text(size = labelsize,face="bold"),
            plot.title = element_text(size = labelsize, hjust=0.5,face="bold"),
            legend.title = element_blank(),
            legend.text = element_text(size = labelsize))+
      # legend.position = c(0.9,0.85))+
      labs(x= "",y =yname,title = name)
    #guides(fill = FALSE,colour = FALSE)
    if (GroupNum == 2){
      p9 <- p9+#标记P值
        #标记P值
        #stat_compare_means(aes(label =..p.format..),method = "t.test", method.args = list(var.equal = TRUE),label.x.npc = "center")
        #标记是否显著
        stat_compare_means(aes(group=group),label = "p.signif",bracket.size=0.5,method = "t.test",method.args = list(var.equal = TRUE),label.x.npc = "center",symnum.args =list(cutpoints = c(0, 0.01, 0.05, 1), symbols = c("**", "*", " ")))
    }else{
      p9 <- p9+#标记P值
        #stat_compare_means(aes(label =..p.format..),method = "anova",label.x.npc = "center")
        stat_compare_means(label = "p.signif",bracket.size=0.5,method = "anova",label.x.npc = "center",symnum.args =list(cutpoints = c(0, 0.01, 0.05, 1), symbols = c("**", "*", " ")))
    }
    ggsave(filename = paste(Chain_path,levels(DATA$Class)[i],"_carbon_chain.png",sep=""),p9, device = "png",  width = awidth, height = 0.5*awidth, units = "cm", dpi = 300,limitsize = FALSE)
    ggsave(filename = paste(Chain_path,levels(DATA$Class)[i],"_carbon_chain.pdf",sep=""),p9, device = "pdf",  width = 0.5*awidth, height = 0.25*awidth,limitsize = FALSE)
  }
  
  
  for (i in 1:length(levels(DATA$Class))){
    print(levels(DATA$Class)[i])
    tryCatch({
    ClassData <- ExtractClasses_1(DATA,levels(DATA$Class)[i])
    draw_cc(DATA,levels(DATA$Class)[i])
    },error=function(e){print(e)})
  }
  
  # ******************************************************************************************************************* 
  # 06. Lipid Saturation Analysis
  # *******************************************************************************************************************  
  bond_path <- paste(path,"06. Lipid Saturation Analysis/",sheetnames[w],"/",sep="")
  dir.create(bond_path,recursive = T) 
  draw_bond <- function(DATA,class){
    name <- class
    ClassData <- ExtractClasses_1(DATA,class)
    ClassData$bond  <- as.factor(as.vector(ClassData$bond))
    bond_data <- ddply(ClassData,.(bond),function(x){apply(x[,c(1:(ncol(x)-2))],2,sum,na.rm = TRUE)}) #ddply
    rownames(bond_data)<- bond_data[,1]
    bond_data <- bond_data[,-c(1)]
    bond_data_out<- bond_data 
    bond_data_out$bond <- row.names(bond_data_out)
    write.table(bond_data_out,file=paste(bond_path,name,"_bond_data.xls",sep=""),sep="\t",na="",row.names=FALSE, col.names = TRUE) 
    
    bond_data <- as.data.frame(t(bond_data),stringsAsFactors = FALSE) 
    
    #Class_bond <- data.frame(bond_data, group = gsub('-\\d+$',"",rownames(bond_data)), check.names = F)
    Class_bond <- data.frame(bond_data, group = groupinfo$group, check.names = F)
    df7 <- melt(Class_bond, id = c("group"), measure = c(1:(length(colnames(Class_bond))-1)), variable.name = "bond", value.name = "value") 
    df7$bond <-as.numeric(as.character(df7$bond))  #转换成字符串，再按照数字排序
    df7<- df7[order(df7$bond),]
    df7$bond <- as.factor(df7$bond)
    df7$group <- factor(df7$group,levels = tab)
    
    ClassData$molecular  <- as.factor(as.vector(ClassData$molecular))
    mo_data <- ddply(ClassData,.(molecular),function(x){apply(x[,c(1:(ncol(x)-2))],2,sum,na.rm = TRUE)}) #ddply
    print("===============p7=====================")
    p7 <- ggplot(df7, aes(x = bond, y = value,fill=group)) +
      #geom_bar(stat = "summary", fun.y = mean, position = position_dodge(0.4),width=0.4) +
      geom_bar(stat = "summary", fun = mean, position = position_dodge(0.4),width=0.4) +
      scale_fill_manual(values= chain_col)+
      stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",width = 0.2,position=position_dodge(width = 0.4))+
      theme_bw()+
      theme(panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            panel.border=element_rect(colour = "black", fill = NA),  #边框
            axis.line=element_line(size=0.2),
            axis.text.x=element_text(colour="black",size = 10, hjust = 0.5,vjust = 1),
            axis.text.y=element_text(colour="black",size = 10),
            axis.title.x=element_blank(),
            axis.title.y=element_text(size = 13,face="bold"),
            plot.title = element_text(size = 15, hjust=0.5,face="bold"),
            legend.title = element_blank())+
      #legend.position = c(0.9,0.85))+
      labs(x= "",y =yname,title = name)
    #guides(fill = FALSE,colour = FALSE)
    if (GroupNum == 2){
      p7 <- p7+#标记P值
        #标记P值
        #stat_compare_means(aes(label =..p.format..),method = "t.test", method.args = list(var.equal = TRUE),label.x.npc = "center")
        #标记是否显著
        stat_compare_means(aes(group=group),label = "p.signif",bracket.size=0.5,method = "t.test",method.args = list(var.equal = TRUE),label.x.npc = "center",symnum.args =list(cutpoints = c(0, 0.01, 0.05, 1), symbols = c("**", "*", " ")))
    }else{
      p7 <- p7+#标记P值
        #stat_compare_means(aes(label =..p.format..),method = "anova",label.x.npc = "center")
        stat_compare_means(label = "p.signif",bracket.size=0.5,method = "anova",label.x.npc = "center",symnum.args =list(cutpoints = c(0, 0.01, 0.05, 1), symbols = c("**", "*", " ")))
    }
    ggsave(filename = paste(bond_path,levels(DATA$Class)[i],"_class.png",sep=""),p7, device = "png",  width = 25, height = 16, units = "cm", dpi = 300)
    ggsave(filename = paste(bond_path,levels(DATA$Class)[i],"_class.pdf",sep=""),p7, device = "pdf",  width = 13, height = 8)
    return(p7)
  }
  
  for (i in 1:length(levels(DATA$Class))){
    ClassData <- ExtractClasses_1(DATA,levels(DATA$Class)[i])
    draw_bond(DATA,levels(DATA$Class)[i])
  }
  # *******************************************************************************************************************
  # 04. Lipid Concentration Analysis/Species/Univariate Statistical Analysis
  # 火山图
  # *******************************************************************************************************************
      if (GroupNum ==2){
   
    vol_path <- paste(path,"04. Lipid Concentration Analysis/Species/Univariate Statistical Analysis/",sheetnames[w],"/",sep="")
    dir.create(vol_path,recursive = T) 
    VolData <- ExtractClasses(DATA,"NA")
    result <- Differential(VolData,tab)               # 返回matrix数据结构不能够用列名访问变量
    Pvalue <- result[,(length(result[1,])-1)]
    FC <- result[,length(result[1,])]
    logFC<-log2(FC)
    PValue<- (-log10(Pvalue))
    ID_list <- paste0(dataname,"_",row.names(result))
    cols<-as.factor((logFC >log2(fold)| logFC<log2(1/fold)) & PValue > -log10(0.05))
    
    colsu <- which(logFC >log2(1.5) & PValue > -log10(0.05))
    colsd <- which(logFC <log2(1/1.5) & PValue > -log10(0.05))
    cols1 <- vector()
    cols1[colsu] <- "#FF0099FF" #red
    cols1[colsd] <- "#009ad6" #BLUE
    cols1[setdiff(seq(1,nrow(VolData),1),union(colsu,colsd))] <- "#000000" #黑色
    xmax<-max(abs(logFC),na.rm =TRUE)
    ymax<-max(PValue,na.rm =TRUE)

    updown = ifelse(logFC >log2(fold) & PValue > -log10(0.05),"up","nor")
        updown[which(logFC <log2(1/fold) & PValue > -log10(0.05))] = "down"
    datadf = data.frame("ID"= ID_list,"logFC"=logFC,"PValue"=PValue,"updown"=updown)
        datadf_up = datadf[datadf$updown=="up",]
        datadf_up = datadf_up[order(-datadf_up$logFC),]
        if(nrow(datadf_up)>10){
        datadf_up$ID[c(11:nrow(datadf_up))] = NA}
        datadf_up$col = rep("#FF0099FF",nrow(datadf_up))
        #datadf_up = datadf_up[c(1:10),]
        datadf_down = datadf[datadf$updown=="down",]
        datadf_down = datadf_down[order(datadf_down$logFC),]
        if(nrow(datadf_down)>10){
        datadf_down$ID[c(11:nrow(datadf_down))] = NA}
        datadf_down$col = rep("#FF0099FF",nrow(datadf_down))
        #datadf_down = datadf_down[c(1:10),]
        datadf_nor = datadf[datadf$updown=="nor",]
        datadf_nor$ID = NA
        datadf_nor$col = rep("#000000",nrow(datadf_nor))
        datadf_anno = rbind(datadf_up,datadf_down,datadf_nor)
        ########################################
             if(sum(grepl("up",datadf_anno$updown))==0 && sum(grepl("down",datadf_anno$updown))==0 ){
          datadf_anno$updown = factor(datadf_anno$updown,levels=c("nor"))
          xxcol = c("#000000")
        }else if(sum(grepl("up",datadf_anno$updown))==0){
          datadf_anno$updown = factor(datadf_anno$updown,levels=c("down","nor"))
          xxcol = c("#FF0099FF","#000000")
        }else if(sum(grepl("down",datadf_anno$updown))==0){
          datadf_anno$updown = factor(datadf_anno$updown,levels=c("up","nor"))
          xxcol = c("#FF0099FF","#000000")
        }else{
          datadf_anno$updown = factor(datadf_anno$updown,levels=c("up","down","nor"))
          xxcol = c("#FF0099FF","#FF0099FF","#000000")
        }
        #datadf_anno$updown = factor(datadf_anno$updown,levels=c("up","down","nor"))

        ##################################### colcano_plot top_up_10 top_down_10 annotation

        library(ggrepel)
         p1<- ggplot(data=datadf_anno,aes(x=logFC, y =PValue, colour= updown)) +
      #scale_color_manual(values= c("#FF0099FF","#FF0099FF","#000000"))+
     scale_color_manual(values= xxcol)+
      geom_point(shape = 1) + #,alpha =0.5
      #geom_text_repel(aes(label=ID),vjust=-1,colour="black",size=1,segment.color = "#cccccc", segment.size = 0.3,segment.alpha=0.5) +
      xlim(c(-xmax-1,  xmax+1)) +
      theme_bw(base_size = 12) + #, base_family = "RMN"
      geom_vline(xintercept=c(-log2(1.5),log2(1.5)),lty=2,col="grey",lwd=0.4)+
      geom_hline(yintercept = -log10(0.05),lty=2,col="grey",lwd=0.4)+
      theme(legend.position="none", #"right"
            panel.border = element_rect(size = 0.5),
            panel.grid=element_blank(),
            legend.title = element_text(color="black", size=9),
            legend.text= element_text(color="black", size=8),
            plot.title = element_text(hjust = 0.5,face="bold",size = 14),
            axis.ticks.length = unit(-0.15, 'cm'),
            axis.text.x = element_text(colour = "black",vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
            axis.text.y = element_text(colour = "black",hjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
            axis.title.x = element_text(color="black", size=13),
            axis.title.y = element_text(color="black", size=13))+
      labs(x=paste("log2 Fold change (",tab[1],"/",tab[2],")",sep=""),y="-log10(p-value)",title="Volcano Plot")
    ggsave(filename = paste0(vol_path,"Volcano_Plot.png"),p1, device = "png", width = 23, height = 16, units = "cm", dpi = 300)
    ggsave(filename = paste0(vol_path,"Volcano_Plot.pdf"),p1, device = "pdf", width = 23/2.54, height =16/2.54)

    print("===============p11=====================")
    #print(head(datadf_anno))

    p11 <- ggplot(data=datadf_anno,aes(x=logFC, y =PValue, colour= updown)) +
      #scale_color_manual(values= c("#FF0099FF","#FF0099FF","#000000"))+
      scale_color_manual(values= xxcol)+
      geom_point(shape = 1) + #,alpha =0.5
      geom_text_repel(aes(label=ID),vjust=-1,colour="black",size=1,segment.color = "#cccccc", segment.size = 0.3,segment.alpha=0.5) +
      xlim(c(-xmax-1,  xmax+1)) +
      theme_bw(base_size = 12) + #, base_family = "RMN"
      geom_vline(xintercept=c(-log2(1.5),log2(1.5)),lty=2,col="grey",lwd=0.4)+
      geom_hline(yintercept = -log10(0.05),lty=2,col="grey",lwd=0.4)+
      theme(legend.position="none", #"right"
            panel.border = element_rect(size = 0.5),
            panel.grid=element_blank(),
            legend.title = element_text(color="black", size=9),
            legend.text= element_text(color="black", size=8),
            plot.title = element_text(hjust = 0.5,face="bold",size = 14),
            axis.ticks.length = unit(-0.15, 'cm'),
            axis.text.x = element_text(colour = "black",vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
            axis.text.y = element_text(colour = "black",hjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
            axis.title.x = element_text(color="black", size=13),
            axis.title.y = element_text(color="black", size=13))+
      labs(x=paste("log2 Fold change (",tab[1],"/",tab[2],")",sep=""),y="-log10(p-value)",title="Volcano Plot")
    ggsave(filename = paste0(vol_path,"Volcano_gganno_Plot.png"),p11, device = "png", width = 23, height = 16, units = "cm", dpi = 300)
    ggsave(filename = paste0(vol_path,"Volcano_gganno_Plot.pdf"),p11, device = "pdf", width = 23/2.54, height =16/2.54)


    #pdf(file = paste(vol_path,"Volcano_Plot.pdf",sep=""),width = 11,height = 6)
    #plot2 <- dev.cur()   #记录pdf设备
    #png(filename = paste(vol_path,"Volcano_Plot.png",sep=""),width = 23, height = 12, units = "cm",res = 300)
    #dev.control("enable")
    #par(mar=c(4,8,5,8)+0.1,font.lab=2,cex.lab=1,cex.axis=0.8,font=2,cex=1,mgp=c(2,.7,0), tck=-.01,col="black")
    ##plot(logFC,PValue,xlim=c(-xmax-1, xmax+1),xlab="", ylab="",col=cols1) #区分蓝红
    #plot(logFC,PValue,xlim=c(-xmax-1, xmax+1),xlab="", ylab="",col=c("#000000","#FF0099FF")[cols]) #仅红色表示差异V3报告
    #abline(v=log2(fold),lty=2,col="gray")
    #abline(v=log2(1/fold),lty=2,col="gray")
    #abline(h=-log10(0.05),lty=2,col="gray")
    #mtext(paste("log2 Fold change (",tab[1],"/",tab[2],")",sep=""),side=1,line=2.5)
    #mtext("Volcano Plot",side=3,line=2.5,cex=1.5)
    #mtext("-log10(p-value)",side=2,line=4)
    #dev.copy(which= plot2)   #记录pdf设备  #复制来自png设备的图片到pdf
    #dev.off()
    #dev.off()
    #    ####################################  注释
    #    updown = ifelse(logFC >log2(fold) & PValue > -log10(0.05),"up","nor")
    #    updown[which(logFC <log2(1/fold) & PValue > -log10(0.05))] = "down"
    #datadf = data.frame("ID"= ID_list,"logFC"=logFC,"PValue"=PValue,"updown"=updown)
    #    datadf_up = datadf[datadf$updown=="up",]
    #    datadf_up = datadf_up[order(-datadf_up$logFC),]
    #    #datadf_up$ID[c(11:nrow(datadf_up))] = NA
    #    datadf_up = datadf_up[c(1:10),]
    #    datadf_down = datadf[datadf$updown=="down",]
    #    datadf_down = datadf_down[order(datadf_down$logFC),]
    #    #datadf_down$ID[c(11:nrow(datadf_down))] = NA
    #    datadf_down = datadf_down[c(1:10),]
    #    datadf_anno = rbind(datadf_up,datadf_down)
    #
    #    pdf(file = paste(vol_path,"Volcano_anno_Plot.pdf",sep=""),width = 11,height = 6)
    #plot4 <- dev.cur()   #记录pdf设备
    #png(filename = paste(vol_path,"Volcano_anno_Plot.png",sep=""),width = 23, height = 12, units = "cm",res = 300)
    #dev.control("enable")
    #par(mar=c(4,8,5,8)+0.1,font.lab=2,cex.lab=1,cex.axis=0.8,font=2,cex=1,mgp=c(2,.7,0), tck=-.01,col="black")
    ##plot(logFC,PValue,xlim=c(-xmax-1, xmax+1),xlab="", ylab="",col=cols1) #区分蓝红
    #plot(logFC,PValue,xlim=c(-xmax-1, xmax+1),xlab="", ylab="",col=c("#000000","#FF0099FF")[cols]) #仅红色表示差异V3报告
    #text(datadf_anno$logFC,datadf_anno$PValue,datadf_anno$ID,cex=0.3,col="blue")
    #abline(v=log2(fold),lty=2,col="gray")
    #abline(v=log2(1/fold),lty=2,col="gray")
    #abline(h=-log10(0.05),lty=2,col="gray")
    #mtext(paste("log2 Fold change (",tab[1],"/",tab[2],")",sep=""),side=1,line=2.5)
    #mtext("Volcano Plot",side=3,line=2.5,cex=1.5)
    #mtext("-log10(p-value)",side=2,line=4)
    #dev.copy(which= plot4)   #记录pdf设备  #复制来自png设备的图片到pdf
    #dev.off()
    #dev.off()
    #    ##########################################################

    # 数据2:VOL差异，（FC 1.5&P-value<0.05）
    # *******************************************************************************************************************
    # 04. Lipid Concentration Analysis/Species/Univariate Statistical Analysis
    # 火山图差异的分子图
    # *******************************************************************************************************************  
    #voldiff<- read.table(paste(datapath,"voldiff.txt",sep = ""),sep="\t",header=TRUE,check.names=F)
    #voldiff$Class <- as.factor(voldiff$Class)
    draw_mo <- function(DATA,class){
      name <- class
      ClassData <- ExtractClasses_1(DATA,class)
      ClassData$molecular  <- as.factor(as.vector(ClassData$molecular))
      mo_data <- ddply(ClassData,.(molecular),function(x){apply(x[,c(1:(ncol(x)-2))],2,sum,na.rm = TRUE)}) #ddply
      modi <- function(mo_data) {
        rownames(mo_data)<- mo_data[,1]
        mo_data <- mo_data[,-c(1)]
        mo_data <- as.data.frame(t(mo_data),stringsAsFactors = FALSE)  
      }
      mo_data <- modi(mo_data)
      mo_data_out <- as.data.frame(t(mo_data))
      mo_data_out$molecular <-row.names(mo_data_out)
      write.table(mo_data_out,file=paste(vol_path,name,"_mo_data.xls",sep=""),sep="\t",na="",row.names=FALSE, col.names = TRUE) 
      
      #Class_mo<- data.frame(mo_data, group = gsub('-\\d+$',"",rownames(mo_data)), check.names = F)
      Class_mo<- data.frame(mo_data, group = groupinfo$group, check.names = F)
      df8 <- melt(Class_mo, id = c("group"), measure = c(1:(length(colnames(Class_mo))-1)), variable.name = "mo", value.name = "value") 
      df8 $group <- factor(df8$group,levels = tab)
      if(ncol(Class_mo)<9) {
        awidth <- 18
        labelsize <- 5
      }else if(ncol(Class_mo)< 90) {
        awidth <- 2*ncol(Class_mo) 
        labelsize <- 13 
      }else if (ncol(Class_mo) < 120){
        awidth <- 2*ncol(Class_mo) 
        labelsize <-  10
      } else{
        awidth <- 200
        labelsize <- 9
      }
      print("===============p8=====================")
      p8 <- ggplot(df8, aes(x = mo, y = value,fill=group)) +
        #geom_bar(stat = "summary", fun.y = mean, position = position_dodge(0.4),width=0.4) +
        geom_bar(stat = "summary", fun= mean, position = position_dodge(0.4),width=0.4) +
        scale_fill_manual(values=c("#faa755", "#aa2116"))+
        stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",width = 0.2,position=position_dodge(width = 0.4))+
        #标记P值
        #stat_compare_means(aes(label =..p.format..),method = "t.test", method.args = list(var.equal = TRUE),label.x.npc = "center")+
        #标记是否显著
        stat_compare_means(aes(group=group),label = "p.signif",bracket.size=0.5,method = "t.test",method.args = list(var.equal = TRUE),label.x.npc = "center",symnum.args =list(cutpoints = c(0, 0.01, 0.05, 1), symbols = c("**", "*", " ")))+
        theme_bw()+
        theme(panel.grid.minor = element_blank(),
              panel.grid.major = element_blank(),
              panel.border=element_rect(colour = "black", fill = NA),  #边框
              axis.line=element_line(size=0.2),
              axis.text.x=element_text(angle = 45,colour="black",size = labelsize, hjust = 1,vjust = 1),
              axis.text.y=element_text(colour="black",size = labelsize),
              axis.title.x=element_blank(),
              axis.title.y=element_text(size = labelsize,face="bold"),
              plot.title = element_text(size = labelsize, hjust=0.5,face="bold"),
              legend.title = element_blank(),
              legend.text = element_text(size = labelsize))+
        # legend.position = c(0.9,0.85))+
        labs(x= "",y =yname,title = name)
      #guides(fill = FALSE,colour = FALSE)
      
      ggsave(filename = paste(vol_path,name,"_molecular.png",sep=""),p8, device = "png",  width = awidth, height = 0.5*awidth, units = "cm", dpi = 300,limitsize = FALSE)
      ggsave(filename = paste(vol_path,name,"_molecular.pdf",sep=""),p8, device = "pdf",  width = 0.5*awidth, height = 0.25*awidth,limitsize = FALSE)
    }
    
    
    for (i in 1:length(unique(voldiff$Class))){
      ClassData <- ExtractClasses_1(voldiff,unique(voldiff$Class)[i])
      draw_mo(voldiff,unique(voldiff$Class)[i])
    }
    
    # 数据3:差异，（VIP>1&P-value<0.05）
    # *******************************************************************************************************************
    # 04. Lipid Concentration Analysis/Species/Bubble Plot
    # 差异分子气泡图
    # *******************************************************************************************************************  
    #diff <- read.table(paste(datapath,"diff.txt",sep = ""),sep="\t",header=TRUE,check.names=F)
    Bubble_path <- paste(path,"04. Lipid Concentration Analysis/Species/Bubble Plot/",sheetnames[w],"/",sep="")
    dir.create(Bubble_path,recursive = T) 
    DIFF <- diff
    Bubble_1 <- DIFF[,4:ncol(DIFF)]
    Bubble_2 <- as.data.frame(Differential(Bubble_1,tab))
    Bubble_mean <- as.data.frame(rowMean_auto(tab,Bubble_1) )

    #### Bug: 20210626 - 02
    #### 如果仅有一个差异分子，则需要转置
    if (nrow(DIFF) == 1){
       Bubble_mean <- as.data.frame(t(Bubble_mean))
    }
    #### End-Bug: 20210626 - 02


    Bubble_2$pd <- (Bubble_mean[,1]-Bubble_mean[,2])/((Bubble_mean[,1]+Bubble_mean[,2])/2)*100
    Bubble_2$class <-DIFF[,3]
    Bubble_2$psize<- ifelse(Bubble_2$Pvalue < 0.01,6,2)
    print("===============p10=====================")
    p10 <- ggplot(data = Bubble_2,aes(x = pd,y = class,size= psize)) +
      geom_point(shape = 21,colour = "black",aes(fill = class,alpha = 0.4),show.legend = F)+
      geom_point(shape = 21,colour = "black",aes(size= psize),show.legend = F)+
      #scale_x_continuous(limits = c(-50,200))+
      #scale_fill_manual(values=col2(length(unique(Bdata2$class))))+
      #scale_fill_manual(values= brewer.pal(length(unique(Bubble_2$class)),"RdYlBu"))+colpalette(GroupNum)
      scale_fill_manual(values= colpalette(length(unique(Bubble_2$class))))+
      scale_size_area(max_size = 15)+
      theme_bw()+
      theme(panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            panel.border=element_rect(colour = "black", fill = NA),  #边框
            axis.line=element_line(size=0.2),
            axis.text.x=element_text(colour="black",size = 10, hjust = 1,vjust = 1),
            axis.text.y=element_text(colour="black",size = 10),
            axis.title.x=element_text(size = 13,face="bold"),
            axis.title.y=element_text(size = 13,face="bold"),
            plot.title = element_text(size = 15, hjust=0.5,face="bold"))+
      geom_vline(xintercept = 0,lty = 3)+
      # legend.title = element_blank())+
      labs(x="Percentage difference(%)",y = "Class" ) 
    ggsave(filename = paste(Bubble_path,"diff_Bubble.png",sep=""),p10, device = "png",width = 20, height = 20, units = "cm", dpi = 300)
    ggsave(filename = paste(Bubble_path,"diff_Bubble.pdf",sep=""),p10, device = "pdf",width = 9, height = 9)
    while (!is.null(dev.list()))  dev.off()  
  }
  # *******************************************************************************************************************
  # 04. Lipid Concentration Analysis/Species/Hierarchical Clustering Analysis
  # 热图
  # *******************************************************************************************************************  
  #diff <- read.table(paste(datapath,"diff.txt",sep = ""),sep="\t",header=TRUE,check.names=F)
  DIFF <- diff
  cluster_path <- paste(path,"04. Lipid Concentration Analysis/Species/Hierarchical Clustering Analysis/",sheetnames[w],"/",sep="")
  dir.create(cluster_path,recursive = T)   
  DiffData <- ExtractClasses(DIFF,"NA")
  ClusterData  <- DiffData
  # Auto scaling	(mean-centered and divided by the standard deviation of each variable)
  for(i in 1:length(ClusterData[,1])){
    ClusterData[i,] <- (ClusterData[i,] - mean(ClusterData[i,],na.rm=TRUE))/sd(ClusterData[i,],na.rm=TRUE)
  }
  ###样本聚类
  #20181016新增循环出图
  row_height <- as.numeric(nrow(ClusterData))
  max_name_width <- as.numeric(max(nchar(row.names(ClusterData))))
  if (max_name_width > 30){
    pic_width <- 2/3*max_name_width + 5
  }else{
    pic_width <- 25
  }
  while (!is.null(dev.list()))  dev.off()
  ###样本聚类
  if (row_height > 4){
    if (row_height < 11){
      a1 <- 1.5
      a2 <- 4
      png(filename =  paste(cluster_path,"Heatmap_sample.png",sep=""), width = pic_width, height = 15,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap_sample.pdf",sep=""),width = pic_width/2.5, height = 6)
    }else if (row_height < 17){
      a1 <- 1.5
      a2 <- 4
      png(filename =  paste(cluster_path,"Heatmap_sample.png",sep=""), width = pic_width, height = 18,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap_sample.pdf",sep=""),width = pic_width/2.5, height = 8)
    }else if (row_height < 30){
      a1 <- 1.5
      a2 <- 4
      png(filename =  paste(cluster_path,"Heatmap_sample.png",sep=""), width = pic_width, height = row_height/1.2,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap_sample.pdf",sep=""),width = pic_width/2.5, height = row_height/3)
    }else if (row_height < 40){
      a1 <- 1.5
      a2 <- 4
      png(filename =  paste(cluster_path,"Heatmap_sample.png",sep=""), width = pic_width, height = row_height/2.05,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap_sample.pdf",sep=""),width = pic_width/2.4, height = row_height/4.2)
    }else if (row_height < 60){
      a1 <- 1
      a2 <- 4
      png(filename =  paste(cluster_path,"Heatmap_sample.png",sep=""), width = pic_width, height = row_height/2.05,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap_sample.pdf",sep=""),width = pic_width/2.3, height = row_height/5)
    }else if (row_height < 79){
      a1 <- 1
      a2 <- 5
      png(filename =  paste(cluster_path,"Heatmap_sample.png",sep=""), width = pic_width, height = row_height/2.5,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap_sample.pdf",sep=""),width = pic_width/2.3, height = row_height/5)
    }else if (row_height < 100){
      a1 <- 1
      a2 <- 7 
      png(filename =  paste(cluster_path,"Heatmap_sample.png",sep=""), width = pic_width, height = row_height/2.5,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap_sample.pdf",sep=""),width = pic_width/2.5, height = row_height/5)
    }else if (row_height < 170){
      a1 <- 1
      a2 <- 9 
      png(filename =  paste(cluster_path,"Heatmap_sample.png",sep=""), width = pic_width, height = row_height/2.6,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap_sample.pdf",sep=""),width = pic_width/2.5, height = row_height/5)
    }else{
      a1 <- 0.5
      a2 <- 8  
      png(filename =  paste(cluster_path,"Heatmap_sample.png",sep=""), width = pic_width, height = row_height/2.4,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap_sample.pdf",sep=""),width = pic_width/2.5, height = row_height/5.5)
    }
    par(mar=c(4, 4, 3, 4)+0.1,family="Times",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
    cluster <- heatmap.2(ClusterData,Rowv=T, Colv=T, col = greenred(75),margins=c(8,10),cexRow=0.7,cexCol=1,trace="none",density.info="none",scale="none",key.par=list(mgp=c(1.5, 0.5, 0),mar=c(3, 2.5, 6, 0)),lhei = c(a1,a2),lwid = c(1,3))
    dev.off()
    
    par(mar=c(4, 4, 3, 4)+0.1,family="RMN",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
    cluster <- heatmap.2(ClusterData,Rowv=T, Colv=T, col = greenred(75),margins=c(8,10),cexRow=0.7,cexCol=1,trace="none",density.info="none",scale="none",key.par=list(mgp=c(1.5, 0.5, 0),mar=c(3, 2.5, 6, 0)),lhei = c(a1,a2),lwid = c(1,3))
    dev.off()
    
    
    #样本不聚类 
    if (row_height < 11){
      a1 <- 1.5
      a2 <- 4
      png(filename =  paste(cluster_path,"Heatmap.png",sep=""), width = pic_width, height = 15,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap.pdf",sep=""),width = pic_width/2.5, height = 6)
    }else if (row_height < 17){
      a1 <- 1.5
      a2 <- 4
      png(filename =  paste(cluster_path,"Heatmap.png",sep=""), width = pic_width, height = 18,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap.pdf",sep=""),width = pic_width/2.5, height = 8)
    }else if (row_height < 30){
      a1 <- 1.5
      a2 <- 4
      png(filename =  paste(cluster_path,"Heatmap.png",sep=""), width = pic_width, height = row_height/1.2,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap.pdf",sep=""),width = pic_width/2.5, height = row_height/3)
    }else if (row_height < 40){
      a1 <- 1.5
      a2 <- 4
      png(filename =  paste(cluster_path,"Heatmap.png",sep=""), width = pic_width, height = row_height/2.05,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap.pdf",sep=""),width = pic_width/2.4, height = row_height/4.5)
    }else if (row_height < 60){
      a1 <- 1
      a2 <- 4
      png(filename =  paste(cluster_path,"Heatmap.png",sep=""), width = pic_width, height = row_height/2.05,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap.pdf",sep=""),width = pic_width/2.3, height = row_height/4.5)
    }else if (row_height < 79){
      a1 <- 1
      a2 <- 5
      png(filename =  paste(cluster_path,"Heatmap.png",sep=""), width = pic_width, height = row_height/2.5,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap.pdf",sep=""),width = pic_width/2.3, height = row_height/5)
    }else if (row_height < 100){
      a1 <- 1
      a2 <- 7
      png(filename =  paste(cluster_path,"Heatmap.png",sep=""), width = pic_width, height = row_height/2.5,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap.pdf",sep=""),width = pic_width/2.5, height = row_height/5)
    }else if (row_height < 170){
      a1 <- 1
      a2 <- 9 
      png(filename =  paste(cluster_path,"Heatmap.png",sep=""), width = pic_width, height = row_height/2.6,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap.pdf",sep=""),width = pic_width/2.5, height = row_height/5)
    }else{
      a1 <- 0.5
      a2 <- 8  
      png(filename =  paste(cluster_path,"Heatmap.png",sep=""), width = pic_width, height = row_height/2.4,units ="cm",res=300)
      pdf(file =  paste(cluster_path,"Heatmap.pdf",sep=""),width = pic_width/2.5, height = row_height/5.5)
    }
    par(mar=c(4, 4, 3, 4)+0.1,family="Times",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
    cluster <- heatmap.2(ClusterData,Rowv=T, Colv=F, col = greenred(75),margins=c(8,10),cexRow=0.7,cexCol=1,trace="none",density.info="none",scale="none",key.par=list(mgp=c(1.5, 0.5, 0),mar=c(3, 2.5, 6, 0)),lhei = c(a1,a2),lwid = c(1,3))
    dev.off()
    par(mar=c(4, 4, 3, 4)+0.1,family="RMN",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
    cluster <- heatmap.2(ClusterData,Rowv=T, Colv=F, col = greenred(75),margins=c(8,10),cexRow=0.7,cexCol=1,trace="none",density.info="none",scale="none",key.par=list(mgp=c(1.5, 0.5, 0),mar=c(3, 2.5, 6, 0)),lhei = c(a1,a2),lwid = c(1,3))
    dev.off()
  }else{
    cat("", file =paste(cluster_path,"差异物过少热图无意义.txt",sep="" ), append = TRUE)
  }
  
  # ***********************************************************************************
  # 04. Lipid Species Analysis/Correlation Analysis
  # *******************************************************************************************************************  
  cor_path <- paste(path,"04. Lipid Concentration Analysis/Species/Correlation Analysis/",sheetnames[w],"/",sep="")
  dir.create(cor_path,recursive = T)
  if (nrow(DiffData) != 1 ){
  #### dedug20210626-01
  #### 20210626 - pfliu
  #### 如果只有一个差异显著的脂质分子，不进行相关性计算，不进行相关性绘图，不进行相关性网络绘制
  LogData  <-log2(DiffData+1)
  
  CorTest <- corr.test(t(LogData),method="pearson",use="pairwise.complete.obs",adjust="none",alpha=0.95,ci=FALSE)
  Cor <-CorTest$r; P<-CorTest$p
  wl <- ncol(Cor)
  if (wl < 50 ){
    ww =20
    tlcex= 0.8
    clcex = 1 
  }else if (wl >= 50 & wl < 200 ){
    ww =45
    tlcex= 0.5
    clcex = 2
  }else if(wl > 500 ){
    ww =190
    tlcex= 0.4
    clcex = 6
  }else{
    ww = 0.38*wl
    tlcex= 0.5
    clcex= 3.5
  }
  pdf(file =paste(cor_path,"Cor_heatmap.pdf",sep = ""),width = 0.5*ww,height = 0.5*ww) 
  plot3 <- dev.cur()
  png(filename =paste(cor_path,"Cor_heatmap.png",sep = ""),width = ww,height = ww,units ="cm",bg="white",res=300) 
  dev.control("enable")
  par(mar=c(15,15,5,8)+0.1,font.lab=2,cex.axis=1,cex.lab=1,font=2,cex=1) 
  if(nrow(Cor)>2){ 
     corrplot(Cor,type="full",method="square",col =col6(200),order="hclust",hclust.method = "average",addrect = 3,tl.cex=tlcex,tl.col="black",tl.pos="lt",cl.cex=clcex)
  }
  dev.copy(which= plot3)   #记录pdf设备  #复制来自png设备的图片到pdf
  dev.off()
  dev.off()
  
  # 获得相关矩阵的下三角元素
  # Get lower triangle of the correlation matrix
  get_lower_tri<-function(cormat){
    cormat[upper.tri(cormat)] <- NA #上三角lower.tri(cormat)
    return(cormat)
  }
  
  Cor2 <- get_lower_tri(Cor)
  P2 <- get_lower_tri(P)
  ###network data
  correlation_data1 <- melt(Cor2,id =c(colnames(Cor2),rownames(Cor2)),variable.name = "group", value.name = "r",na.rm = TRUE)
  correlation_data2 <- melt(P2,id =c(colnames(P2),rownames(P2)),variable.name = "group", value.name = "P value",na.rm = TRUE)
  correlation_data <- cbind(correlation_data1,correlation_data2)[,c(1,2,3,6)]
  colnames(correlation_data) <- c("LipidIon1","LipidIon2","Coefficient","P value")
  #新增两列用于CytoScape画边的颜色（LABEL）及粗细（ABS）*************************************
  correlation_data$ABS <- abs(correlation_data$Coefficient)
  myedge <- function(x){
    if (x>0) {
      return("pos")
    } else {
      return("neg")
    }
  }
  correlation_data$LABLE<-unlist(lapply(correlation_data$Coefficient,myedge))
  write.table(correlation_data,paste(cor_path,"network.xls",sep = ""),row.names = FALSE,quote = FALSE,sep = "\t")
  network <- correlation_data[correlation_data$`P value`<0.05&correlation_data$ABS>0.8 &correlation_data$ABS<1,]
  max_nchar <- max(nchar(rownames(CorTest$r)))
  if (nrow(network)>0){
    write.table(network,file=paste(cor_path,"network.txt",sep = ""),sep="\t",quote = FALSE,row.names = FALSE)
 #network_auto
    #network对应的数据结构为graph, 通常用大写字母G表示，顶点的英文为vertex, 用大写字母V表示，边的英文为edge, 用大写字母E表示
    set.seed(1)
    egdes.col <- c("#fa0000", "#0000fa")
    network$numb <- ifelse(network$LABLE=="pos",1 ,2)
    graph <- graph_from_data_frame(network, directed = F)
    l <-layout.fruchterman.reingold(graph)
    #write.table(sort(igraph::degree(graph),decreasing = T), file = paste0(cor_path,"degree.txt"), sep="\t", col.names = FALSE, quote = FALSE)
    outdegree <- sort(igraph::degree(graph), decreasing = T)
    outdegree <- data.frame(Metabolites = names(outdegree), degree = outdegree)
    write.table(outdegree, file = paste0(cor_path,"degree.xls"), sep="\t", row.names = FALSE, quote = FALSE)
    
    # 为node与edge设置虚拟degree与abs
    virtual_DE <- function(x, Type){
      dat <- data.frame(Actual=x, Seq=seq(1, length(x), by=1))
      if(Type=="D"){
        if(max(x)/min(x) < 4){
          section <- c(4, 4 * max(x)/min(x))
        }else section <- c(3, 13)
      }else{
        if(max(x)/min(x) < 1.75){
          section <- c(0.5, 3)
        }else section <- c(0.5, 5)
      }
      value <- seq(section[1], section[2], length.out = length(table(x)))
      virtual <- rep(value, times = as.numeric(table(x)))
      dat <- dat[order(dat$Actual),]
      dat$Virtual <- virtual
      dat <- dat[order(dat$Seq),]
      return(dat)
    }
    Degree <- virtual_DE(x=igraph::degree(graph), Type = "D")
    ABS <- virtual_DE(x=E(graph)$ABS, Type = "A")
    
    V(graph)$color <- "yellow"
    V(graph)$size <- Degree$Virtual
    V(graph)$frame.color <- NA
    V(graph)$shape <- "circle"
    V(graph)$label.color <- "black"
    V(graph)$label.dist <- 0 # 标签与顶点中心的距离
    V(graph)$label.degree <- -pi/2 # 标签相对于顶点的位置(0,pi,pi/2,-pi/2)
    V(graph)$label.family <- "sans"
    E(graph)$width <- ABS$Virtual
    E(graph)$color <- egdes.col[E(graph)$numb]
    
    if(nrow(network) < 20){
      wd <- 18
      ht <- 15
    }else if(nrow(network) < 40){
      wd <- 28
      ht <- 25
    }else{
      wd <- 40
      ht <- 38
    }
    wd <- wd + max_nchar * 0.1
    png(paste0(cor_path, "network.png"), width = wd, height = ht, units = "cm", res = 300)
    par(mar=c(1,.1,.1,1), cex = 1)
    plot.igraph(graph, layout=l,xlim = c(-1.2,1.2),ylim = c(-1.2,1.2))
    dev.off()
    
    pdf(paste0(cor_path, "network.pdf"), width = wd/2.54, height = ht/2.54)
    par(mar=c(.1,.1,.1,.1), cex = 1)
    plot.igraph(graph, layout=l,xlim = c(-1.2,1.2),ylim = c(-1.2,1.2))
    dev.off()
    while (!is.null(dev.list()))  dev.off()
    if (nrow(network) <41000){
      classinfo <- data.frame(name = colnames(P2),class = DIFF$Class)
      circle_data <- as.data.frame(network[,1:3])
      circle_data$class1 <- classinfo$class[match(circle_data$LipidIon1, classinfo$name)]
      circle_data$class2 <- classinfo$class[match(circle_data$LipidIon2, classinfo$name)]
      circle_data <- data.frame(class1 = circle_data$class1,class2 = circle_data$class2,
                                r = circle_data$Coefficient,stringsAsFactors = FALSE)
      circle_data$r <- as.numeric(as.vector(circle_data$r))
      
      cbbPalette <- c("#6495ED", "#87CEEB", "#0000CD", "#63B8FF", "#006400", "#00FF7F","#9400D3","#FFAEB9","#8B5A2B","#FFFF00",
                      "#2F4F4F","#BDB76B","#FF1493","#68838B","#FFE1FF","#D15FEE","#8B2500","#BDB76B","#00FFFF","#A2CD5A",
                      "#B0C4DE","#6495ED","#FFE4E1","#696969","#90EE90","#000000", "#FF7F50","#DC143C","#668B8B","#FFFACD",
                      "#458B74","#B4EEB4","#FFE4E1","#708090","#54FF9F","#6A5ACD","#90EE90","#4682B4","#CD6889","#8B2500",
                      "#8B4513")
      
      #自定义自相关和相关颜色
      circle_dat <- circle_data
      circle_dat <- circle_dat[order(circle_dat$class1),]
      rep_n <- table(circle_dat$class1)
      rep_n <- rep_n [rep_n != 0]
      circle_dat$type <- rep(cbbPalette[1:length(unique(circle_dat$class1))],rep_n)
      grid_col <- cbbPalette[1:length(unique(c(circle_dat$class1,circle_dat$class2)))]
      #grid_col <- unique(circle_dat$type)
      circle_dat$type <-  ifelse(circle_dat$class1 != circle_dat$class2,"#74787c", circle_dat$type)
      
      pdf(paste(cor_path,"circlize.pdf",sep = ""), width=8, height=5, pointsize=8)
      plot4 <- dev.cur()   #记录pdf设备
      png(paste(cor_path,"circlize.png",sep = ""), width = 20,height = 20,units ="cm",res=300)
      dev.control("enable")
      circos.par(gap.after = c(rep(8, length(unique(c(circle_data[[1]],circle_data[[2]]))))))  # 表示元素之间的间隙为8个单位
      chordDiagram(circle_dat[,1:3], col = circle_dat[,4],grid.col = grid_col,transparency = 0.5, 
                   annotationTrack = c("name", "grid"), #不显示刻度
                   annotationTrackHeight =convert_height(c(0.3, 0.3), "mm")) #轨道宽度设置
      #col表示link颜色（mat对应三列1,2,col;邻接列表对应一个向量），grid.col表示外圈颜色，
      circos.clear() 
      dev.copy(which= plot4)   #记录pdf设备  #复制来自png设备的图片到pdf
      dev.off()
      dev.off()
    }else{
      cat("相关性关系对过多，无法绘制和弦图\n", file= paste(cor_path,"备注.txt",sep = ""),sep = "") 
    }
  }else{
    cat("不满足p小于0.05&|r|大于0.8\n", file= paste(cor_path,"备注.txt",sep = ""),sep = "")
  }
  }else{
    #### Endif:dedug20210626-01
    #### 结束差异脂质分子数量判断
    cat("仅有一个差异显著的脂质分子，无法绘制相关性热图，相关性网路图\n", file= paste(cor_path,"备注.txt",sep = ""),sep = "")
  }
}
file.copy(file, paste(pwd,"/报告及附件/",sep="") )
