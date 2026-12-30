#06.24考虑到脂质PRM重名，取消排序VIP
#07.23优化HT2图形
#09.02修复了newname情况下HT2标色的bug
suppressMessages(library(ropls))
library(openxlsx)
library(stringr)
library(dplyr)
library(foreach)
suppressMessages(library(doParallel))
suppressMessages(library(doSNOW))
suppressMessages(library(car))
library(ggplot2)
library(reshape2)
# colpalette <- c("#1d953f","#102b6a","#c77eb5", "#ffce7b", "#2585a6", "purple", "#e0861a", "#d71345", "#6b473c", "#78a355", "#fdb933", "#5e7c85", "#411445", "#c37e00", "#bed742","#009ad6","#9d9087","#aa2116","#225a1f","#f3715c","#7bbfea","#dbce8f","#f8aba6","#778899","#2F4F4F","#2E8B57","#8B6969","#EE2C2C")
colpalette<-c("#1d953f", "#102b6a", "#c77eb5", "#ffce7b", "#2585a6", "purple", "#e0861a", "#d71345", "#6b473c", "#78a355", "#fdb933", "#5e7c85", "#411445", "#c37e00", "#bed742", "#009ad6", "#9d9087", "#aa2116", "#225a1f", "#f3715c", "#7bbfea", "#dbce8f", "#f8aba6", "#778899", "#2F4F4F", "#2E8B57", "#8B6969", "#EE2C2C", "#6495ED", "#87CEEB", "#0000CD", "#63B8FF", "#006400", "#00FF7F", "#9400D3", "#FFAEB9", "#8B5A2B", "#FFFF00", "#BDB76B", "#FF1493")
colpalette1<-c("#1d953f","#102b6a")
print("/database/metabolome/code_Version2/MVDA/MVDA_v4.0.R")
# path <- "/data/user/wshi/Metabo/P20200801949test"
# type <- "n"
# thread <- 40
# setwd(path)
# norm_method <- "sum"  #"sum","log2","log10"，"none"
# scaling <- "par"
# axisR2X <- 1
# ion <- "neg"
################################  QC绘图函数
internal_standards_pic_line  = function (file){
        #file = "C:\\Users\\zylu\\Desktop\\内标测试1.xlsx"
        #data <- read.xlsx(xlsxFile = file, sheet = 1, colNames = T,check.names = F,rowNames=T)
        data <- read.csv(file,header=T,sep = "\t",row.names = 1,check.names=F)
        #data <- read.xlsx(xlsxFile = file, sheet = 1, colNames = T,check.names = F)
        data <- log(data,10)
        data$name = rownames(data)
        data = melt(data)
        colnames(data) = c("group","name","value")
        #### 折线图
        p = ggplot(data,aes(x=name,y=value,group=group,colour=group))+geom_line()
        p = p+labs(x=NULL,y="lg(peak area)",title="internal standards")
        p = p+theme(axis.text.x = element_text(angle = 45,vjust = 0.5))
        p = p+theme(plot.title = element_text(hjust = 0.5))
        p = p+theme(legend.title=element_blank(),legend.text=element_text(size = 5))
        ggsave(paste0("统计分析","/internal_standards.png"),p,height = 6,width = 10)
        ggsave(paste0("统计分析","/internal_standards.pdf"),p,height = 6,width = 10)
  }

  internal_standards_pic  = function (file){
    print(file)
        #file = "C:\\Users\\zylu\\Desktop\\内标测试1.xlsx"
        data <- read.csv(file,header=T,sep = "\t",check.names=F)
        #data <- log(data,10)
        #data$name = rownames(data)
        #data = melt(data)
        #colnames(data) = c("group","name","value")
        #### 折线图
        data$QCRSD[data$QCRSD<0.00000001] = data$QCRSD[data$QCRSD<0.00000001] + 0.00000001
        data$log10RSD = -log(data$QCRSD,10)
        data = data[order(-data$log10RSD),]
        print(data)
        p = ggplot(data,aes(x=name,y=log10RSD))+geom_bar(stat="identity")
        p = p+labs(x=NULL,y="-lg10(QCRSD)",title="internal standards")
        p = p+theme(axis.text.x = element_text(angle = 45,hjust = 1))
        p = p+theme(plot.title = element_text(hjust = 0.5))
        p = p+theme(legend.title=element_blank(),legend.text=element_text(size = 5))
        ggsave(paste0("统计分析","/internal_standards.png"),p,height = 6,width = 10)
        ggsave(paste0("统计分析","/internal_standards.pdf"),p,height = 6,width = 10)
  }
#####
args <- commandArgs(T)
path <- args[1]
type <- args[2]        #项目类型：非靶(nontarget):n 脂质(lipid):l p200(target):t
norm_method <- args[3]  #"sum","log2","log10"，"none"
scaling <- args[4]     #"no"= none, "cen" =center, "par" =pareto, "uv"="standard" 代谢一般是pareto，蛋白一般是standard
axisR2X <-  as.numeric(args[5]) #是否在坐标轴展示R2X  0：默认不展示 1：展示R2X百分比
setwd(path) 
thread <- as.numeric(args[6])

Statpath <- paste0(getwd(),"/统计分析/")
dir.create(Statpath)
Statpath_ci <- paste0(getwd(),"/统计分析-ci/")
dir.create(Statpath_ci)
Statpath_s <- paste0(getwd(),"/统计分析-spec/")
dir.create(Statpath_s)
Statpath_s_ci <- paste0(getwd(),"/统计分析-spec-ci/")
dir.create(Statpath_s_ci)

if (scaling =="par"){
  scaleC <- "pareto"
}else if (scaling =="uv") {
  scaleC <- "standard"
}else if (scaling =="cen") {
  scaleC <- "center"
}else{
  scaleC <- "none"
}

if (type == "n"){
  ion <- args[7]
  if(ion == "pos"){
    ION <- "-POS"
  }else {
    ION <- "-NEG"
  }
  file <- tolower(paste0(ion, "-dele-iso.csv"))
  data <- read.csv(file,sep=",",header=TRUE,encoding='UTF-8',check.names=F,stringsAsFactors = FALSE)
  data <- subset(data,data$name!="")
  if(!is.na(args[8])&!is.na(args[9])){
    m <- as.numeric(args[8])
    n <- as.numeric(args[9])
  }else{
    m <- 1
    n <- 2
  }
  #output path
  Ionpath <- paste0(Statpath,"SIMCAP",ION,"/")
  dir.create(Ionpath)
  Ionpath_ci <- paste0(Statpath_ci,"SIMCAP",ION,"/")
  dir.create(Ionpath_ci)
  Ionpath_s <- paste0(Statpath_s,"SIMCAP",ION,"/")
  dir.create(Ionpath_s)
  Ionpath_s_ci <- paste0(Statpath_s_ci,"SIMCAP",ION,"/")
  dir.create(Ionpath_s_ci)
  picdatapath <- paste0(getwd(),"/picdata",ION,"/") 
  dir.create(picdatapath)
}else{
  ion <- "" 
  ION <- ""
  if(!is.na(args[7])&!is.na(args[8])){
    m <- as.numeric(args[7])
    n <- as.numeric(args[8])
  }else{
    m <- 1
    n <- 2
  }
  if (type == "l"){
    file <- "normeddata_for_simca.xlsx"
  }else{           #type ==t即P200
    #file <- "附件1.xlsx"
    file <- "file11.xls"
  }
  #data <- read.xlsx(xlsxFile = file, sheet = 'MRM结果列表 ', colNames = T,check.names = F)
  data <- read.csv(file,header=T,sep="\t",check.names=FALSE)
  ##################### 内标绘图函数调用   ！！
  if(file.exists("IS.xls")){
      file2 = "IS.xls"
      internal_standards_pic(file2)
      dir.create("报告及附件/")
      #新增QCPath ----------
      QCPath <- paste0(path,"/报告及附件/附件2 Result/01. QC/")
      dir.create(QCPath, recursive = T,showWarnings = F)
      file.copy(paste0(path,"/统计分析","/internal_standards.png"),QCPath)
      file.copy(paste0(path,"/统计分析","/internal_standards.pdf"),QCPath)
  }else{
    print("没有内标的测试文件，请确认输入！")
  }


  colnames(data)[1] <- "name"
  #output path
  Ionpath <- Statpath
  Ionpath_ci <- Statpath_ci
  Ionpath_s <-Statpath_s
  Ionpath_s_ci <- Statpath_s_ci
  picdatapath <- paste0(getwd(),"/picdata/")
  dir.create(picdatapath)
}
# 新增，路镇宇，去除值全部是na的行
#data<-data[-which(apply(data,1,function(x) all(is.na(x[2:ncol(data)])))),] # 通道值 > 0%
#data<-data[complete.cases(data[,2:ncol(data)]),] # 通道值  100%
#data<-data[-which(apply(data,1,function(x) sum(is.na(x[2:length(x)]))>(length(x)/2))),] #通道值 > 50%
#data[is.na(data)]<- 0 # 用 0 填充 数据集中的NA 值
#rownames(data) <- seq(1,nrow(data),1)

# 数据过滤，保留qc和sample组的样本真值留存率0.5以上，从而避免opls模型训练报错
############################################################################
#MCCdata <- alldata_QC[,colnames(alldata_QC) %in% inputname[inputname$group== "QC",]$name]
#filer_data = function(data,inputname){
#    datacutqc = data[,colnames(data) %in% inputname[inputname$group == "QC",]$name]
#    datacutsample = data[,colnames(data) %in% inputname[inputname$group != "QC",]$name]
#    boolist1 = apply(datacutqc,1,function (x) sum(is.na(x))>(length(x)/2))
#  #print(length(boolist1))
#    boolist2 = apply(datacutsample,1,function (x) sum(is.na(x))>(length(x)/2))
#    #print(boolist1 | boolist2)
#    data = data[-which(boolist1 | boolist2),]
#    rownames(data) <- seq(1,nrow(data),1)
#    return(data)
#}
#######################################################################
 filer_data  = function(data,inputname){
   for(eachG in  inputname$group[!duplicated(inputname$group)]){
     print(inputname[inputname$group == eachG,]$name)
     datatab = data[,colnames(data) %in% (inputname[inputname$group == eachG,]$name)]
     print(eachG)
     print(dim(datatab))
     print(head(datatab))
     boolist1 = apply(datatab,1,function (x) sum(is.na(x))>(length(x)/2))
     print(head(boolist1))
     print(length(boolist1))
     if (TRUE %in% boolist1){
     data = data[-which(boolist1),]
     }else{
     data = data
    }
     print(head(data))
   }
   print(head(data))
   rownames(data) <- seq(1,nrow(data),1)
   print("over")
   return(data)
 }


#####################################################################

command <- paste("Rscript MVDA_v3.0.R",path,type,norm_method,scaling,axisR2X,thread,ion,sep = " ")
write.table(command, file = "command_MVDA.txt", quote = F, sep = "\t", row.names = F, col.names = F,append = T) 
#01.07 folders0.txt 写成folders
#默认线程20，组别多可测试多线程
#03.26新增multiscatter
#04.19新增pdf出图
#04.26计算模型时样本数≥7，采用7折交叉验证，否则交叉验证折数等于样本数（留一法）
#04.26对于两两比较，3≤ <6只做PCA;≥6全套
#05.06增加score图展示label
#05.07增加外部读入newname.txt
#05.09优化置信椭圆算法dataEllipse
#05.13更新坐标轴范围计算方法为max（1.05倍椭圆max，点max)
#07.18更新newname.txt的match
#09.10增加参数4,5用于指定总PCA的score图用哪个主成分
#09.19将输入文件folders.txt更名为groupvs.txt，并将其|替换成_后输出为folders.txt  
#09.20优化文件夹结构，输出到统计分析里
#09.27增加Draw_score_ci函数,Draw_score和Draw_score_cilabel位置调整到下方(Draw_score_ci备用，未出图)adj = c(0.5,2.2)
#10.17增加判断样本是否抓全(stop)
#11.19取消newname.txt，更新为newname.xlsx,增加长组名处理,增加oneway.txt、folders1.txt、folders2.txt输出
#11.28优化multiscatter,cex.axis = 0.8,12.06统一坐标轴范围
#12.10 Draw_score图坐标轴范围，增加散点位置最大值*1.2,x_range/y_range;Draw_score_ci也调整1.2
#12.10增加输出以及scoredata和permdata到picdata文件夹
#12.26增加Draw_score_ci各置信区间基础上，绘制整体置信区间（通常注释掉geom_path，在客户需要时取消注释）
#01.07 2.0版本可处理newname.xlsx，过长的sheetname，优化which,取消trait_form
#01.09优化QC ^QC$  ^QC[-\\.]?\\d+$
#03.03增加MCC,HT2
#03.03结尾增加R2Q2.R，输出PCA，PLSDA,OPLSDA等模型数据
#03.12优化stdev label，T2label位置,从0开始
#04.08增加输出normeddata_for_simca
#04.16函数内部输出路径为outpath;check数据是否正确，以及oneway是否抓全，结果输出到各比较组
#04.16增加了一些参数：norm方法及scaling方法
#本代码用于服务器，未定义Times New Roman字体,支持多组比较，但仅对两两比较做PLSDA.OPLSDA
#命令行格式
#time Rscript /home/wshi/code/MVDA.R neg-dele-iso.csv neg /home/wshi/P180087 20(如果要指定score图选1,3主成分，则线程必须输入)
#example：Rscript /home/wshi/code/MVDA.R neg-dele-iso.csv neg /home/wshi/P180087 20 1 3
folders <- read.table("groupvs.txt", sep = "\t", fill = TRUE, quote = "", header = FALSE, comment.char = "", check.names = F, stringsAsFactors = FALSE)
foldersall <- gsub("\\|", "_", folders[,1])
write.table(foldersall, file = "folders.txt", quote = F, sep = "\t", row.names = F, col.names = F) #01.07 folders0.txt 写成folders
all_tab <- as.vector(folders[,1])
all_tab <- unlist(strsplit(as.character(all_tab),"_vs_|\\|",perl = TRUE)) %>% unique()

# 判断各比较组长度，字符数>31输出sheetname.txt, 用于VIP表sheet命名 #01.07
groupvs <- as.vector(folders[, 1])
sheetnames <- c()
sheetnames_txt <- c()
oneway <- c()
ttest <- c()
for (i in 1:length(groupvs)) {
  if(grepl("\\|", groupvs[i], perl = T)){
    oneway <- c(oneway, groupvs[i])
  }else ttest <- c(ttest, groupvs[i])
  if(all(nchar(groupvs) < 31)) {
    sheetnames[i] <- groupvs[i]
  }else{
    sheetnames[i] <- paste(i, str_sub(groupvs[i], end = (30-nchar(i))), sep = ".") #当不可写入sheet名时，sheetname[i]会带序号前缀
    sheetnames_txt[i] <- paste0(i, ".", groupvs[i])
    #print(paste0("[", groupvs[i], "]", " is too long to write in sheetname!"))
    write.table(sheetnames_txt, "Sheetnames.txt", sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE) # 给客户查看
    write.table(sheetnames, "tempname.txt", sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)  # 用于下游写xlsx工作簿中sheetname
  }
}

if(length(ttest) != 0) write.table(ttest, "folders1.txt", sep = "\t", quote = F, col.names = F, row.names = F)

if(length(oneway) != 0){
  #write.table(oneway, "oneway.txt", sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(gsub("\\|", "_", oneway, perl = T), "folders2.txt", sep = "\t", quote = F, col.names = F, row.names = F)
}


if(file.exists("newname.xlsx")){
  newname <- read.xlsx("newname.xlsx", rowNames = F, check.names = F)
  Name <- melt(newname, id = colnames(newname)[1])
  inputname <- dplyr::select(Name, colnames(Name)[1], value) %>% filter(value != "")
  names(inputname) <- c("name", "group")
  inputname <- inputname[order(inputname$group),] #01.07  #保证同一组在表单排序在一起
  print("函数开始")
  print(dim(data))
  data = filer_data(data,inputname)
  print(dim(data))
  print("函数结束")
  print(data[,1])
 # print(inputname[,1])
  #print(colnames(data))
  if (all(unique(inputname[,1]) %in% colnames(data))){
    #print("douzai")
    alldata_QC <- data[,unique(inputname[,1])] 
  }else{
    stop("--------Error!!!!dele-iso.csv sample != newname.xlsx sample----------") 
  }

  if (!all(all_tab %in% unique(inputname[,2]))){    
    stop("--------Error!!!!groupvs not in  newname.xlsx group----------") 
  }
}else{
  alldata_QC <- data[,c(grep("-\\d+$",colnames(data),fixed=FALSE))] 
  samplename <- colnames(data)[grep("-\\d+$", colnames(data))]
  inputname <- data.frame(name = samplename, group = str_remove(samplename, "-\\d+$"))
  inputname <- inputname[order(inputname$group),] 
}
if ("QC" %in% inputname$group){
  inputname <- rbind(filter(inputname, group != "QC"), filter(inputname, group == "QC")) 
}


print("page of 200")
#normaliztion method : "sum","log2","log10"，"none"
alldata_QC <- sapply(alldata_QC, as.numeric)
if (norm_method == "sum") {
  # Normalization by sum样本为列进行标准化 (除以同一样本的和) 
  #alldata_QC <- sapply(alldata_QC, as.numeric)
  alldata_QC <- as.matrix(alldata_QC)
  Sum <- apply(alldata_QC,2,sum,na.rm = TRUE) 
  for (i in 1:length(alldata_QC[1,])){
    alldata_QC[,i] <- alldata_QC[,i]/Sum[i]*1000
  }
}else if (norm_method == "log2"){  
  alldata_QC <- log2(alldata_QC)
}else if (norm_method == "log10"){
  alldata_QC <- log10(alldata_QC)
}else{
  alldata_QC <- alldata_QC
}
print("xxx1")
rownames(alldata_QC) <- data$name 
if(type != "l"){
  normdata <- data.frame(name = rownames(alldata_QC),alldata_QC,check.names = F)
  sty <- createStyle(fontName = "Arial", fontSize = 10)
  wb_mvda <- createWorkbook()
  addWorksheet(wb_mvda, sheet = "normeddata_for_simca",gridLines = TRUE)
  addStyle(wb_mvda,sheet = "normeddata_for_simca",sty,cols = 1:(ncol(normdata)+1),rows = 1:(nrow(normdata)+1),gridExpand = TRUE)
  writeData(wb_mvda,sheet ="normeddata_for_simca",normdata,colNames=TRUE,rowNames=FALSE)
  setColWidths(wb_mvda, sheet ="normeddata_for_simca", cols =1:ncol(normdata), widths = 10)
  saveWorkbook(wb_mvda,paste0(path,"/normeddata_for_simca",ION,".xlsx"),overwrite =TRUE)
}
print ("san dian tu !!")
#基于norm后数据的QC做相关性散点图
QCdata <- alldata_QC[,colnames(alldata_QC) %in% inputname[inputname$group== "QC",]$name]
QCdata[QCdata==0] <- NA  #0值处理为NA可与Perseus1.3.0.4结果一致
QCdata <- log2(QCdata)
mmax <- max(QCdata,na.rm =TRUE)
mmin <- min(QCdata,na.rm =TRUE)
panel.cor <- function(x, y, digits = 3, prefix = "", cex.cor, ...)
{
  points(x,y,pch = 20)
  r <- abs(cor(x, y,use ="na.or.complete",method="pearson"))
  txt <- format(c(r, 0.123456789), digits = digits )[1]
  txt <- paste0(prefix, txt)
  usr <- par("usr"); on.exit(par(usr))
  par(usr = c(0, 1, 0, 1))
  if(missing(cex.cor)) cex.cor <- 0.8/strwidth(txt)
  text(0.3, 0.9, txt, cex = 1.2,col = "blue")
}
a <- ncol(QCdata)*4.5
png(filename = paste0(Ionpath,"MultiScatter",ION,".png"),width = a,height = a,units = "cm",res = 300)
par(tck =0.05)
pairs(QCdata,upper.panel = panel.cor,lower.panel = panel.cor,gap=0.5,cex.axis = 0.8,xlim= c(mmin-1,mmax+1),ylim =c(mmin-1,mmax+1))
dev.off()

# xMN为opls函数的参数x
alldata <-alldata_QC[,colnames(alldata_QC) %in% inputname[inputname$group != "QC",]$name]
xMN_QC <- t(alldata_QC)  # 转置成以样本为行名开始计算 所有样本，含QC供所有组别循环提取
#xMN_QC<-xMN_QC[,-which(apply(xMN_QC,2,function(x) all(is.na(x))))] # 路镇宇新增，去掉全部是NA的列
xMN <- t(alldata)        # 转置成以样本为行名开始计算 xMN为除QC外所有样本
#xMN<-xMN[,-which(apply(xMN,2,function(x) all(is.na(x))))] # 去掉全部是NA的列

#traits信息，即分组信息 #01.07

print("traitsxxx!")
samDF_QC <- inputname
samDF_QC[,1] <- as.character(samDF_QC[,1])
samDF_QC[,2] <- as.character(samDF_QC[,2])
samDF_QC[,1] <- factor(samDF_QC[,1],levels = unique(samDF_QC[,1]))
samDF_QC[,2] <- factor(samDF_QC[,2],levels = unique(samDF_QC[,2]))
samDF <- filter(samDF_QC, group != "QC")
samDF[,1] <- factor(samDF[,1],levels = unique(samDF[,1]))
samDF[,2] <- factor(samDF[,2],levels = unique(samDF[,2]))


print("creat function")
#定义函数
# *******************************************************************************************************************
# 1)kfold()函数----自定义交叉验证数的函数：
# *******************************************************************************************************************
kfold <- function(x){
  if ( nrow(x) >= 7){
    nn = 7
  }else{
    nn <- nrow(x)
  }
  return(nn)
}
# *******************************************************************************************************************
# 2)Draw_score()函数----自定义PCA画图函数：
# *******************************************************************************************************************
Draw_score <- function(modelx = compute_pcaQC,picname = picname,xnumb = 1,ynumb = 2,outpath = Group_path,appearance = attribute_QC){
  print("Draw_score  函数调用")
  if (modelx@typeC == "OPLS-DA"){
    ploMN_out <- data.frame(getScoreMN(modelx),modelx@orthoScoreMN)
    ID <- rownames(ploMN_out)
    ploMN_out <- data.frame(ID,ploMN_out,check.names=F)
    write.table(ploMN_out,paste0(picdatapath,"Score_",picname,".xls"),sep = "\t",row.names = F)
    ploMN <- data.frame(p1 = getScoreMN(modelx),o1 = modelx@orthoScoreMN[,1])
    if (axisR2X == 0){
      xname = "t[1]"
      yname = "to[1]" 
    }else{
      xname = paste0("t[1] (",round(oplsda_g@modelDF[1, "R2X"] * 100),"%)") # opls的score图区别于其他
      yname = "to[1]" # opls的score图区别于其他，X,Y轴分别为t1,to1(得分矩阵为预测和正交合并的两列) 
    }
  }else{
    ploMN <- getScoreMN(modelx)
    ID <- rownames(ploMN)
    ploMN_out <- data.frame(ID,ploMN,check.names=F)
    write.table(ploMN_out,paste0(picdatapath,"Score_",picname,".xls"),sep = "\t",row.names = F)
    ploMN <- as.data.frame(ploMN[,c(xnumb,ynumb)])
    if (axisR2X == 0){
      xname = paste0("t[",xnumb,"]")
      yname = paste0("t[",ynumb,"]")
    }else{
      xname = paste0("t[", xnumb, "] (",round(modelx@modelDF[1, "R2X"] * 100),"%)")
      yname = paste0("t[", ynumb, "] (",round(modelx@modelDF[2, "R2X"] * 100),"%)")  
    }
  }
  colnames(ploMN) <- c(paste0("p",xnumb),paste0("p",ynumb))
  
  match_sample <- match(appearance$name, rownames(ploMN))
  ploMN_temp <- ploMN[match_sample,]
  dat_ploMN <- data.frame(ploMN_temp, appearance, check.names = F)
  dat_ploMN$group = factor(dat_ploMN$group,levels = unique(dat_ploMN$group)) 
  
  colorss <- appearance$color
  shapess <- appearance$shape
  uniq.cols <- unique(dat_ploMN[,c(4,6)])$color
  uniq.pchs <- unique(dat_ploMN[,c(5,6)])$shape
  legend.nm <- unique(as.character(dat_ploMN$group)) 
  if (length(uniq.cols) > 1) {
    names(uniq.cols) <- legend.nm;
  }
  
  #hotFisN <- (nrow(ploMN) - 1) * 2 * (nrow(ploMN )^2 - 1) / (nrow(ploMN) * nrow(ploMN) * (nrow(ploMN) - 2)) * qf(0.95, 2, nrow(ploMN) - 2)
  xy <- as.data.frame (dataEllipse(dat_ploMN[,1],dat_ploMN[,2],levels=0.95,draw = FALSE ))
  colnames(xy) <- c("x","y")
  x_range <- c(-1, 1) * max(1.05*max(abs(xy$x)), 1.2*max(abs(dat_ploMN[, 1])))
  y_range <- c(-1, 1) * max(1.05*max(abs(xy$y)), 1.2*max(abs(dat_ploMN[, 2])))
  
  
  png(filename = paste0(outpath,picname,".png"),width = 26,height = 22,units = "cm",res = 300)
  par(mar=c(5, 5, 3, 3)+0.1,font.lab=1,font.axis=1,cex.lab=1.5,cex.axis=1.2,las=1,cex.main = 1.5,xpd=FALSE,tck = 0.01) 
  plot(dat_ploMN[,1:2],main=paste0("Scores (",modelx@typeC,")"),
       xlab = xname,ylab = yname,
       xlim = c(x_range[1],x_range[2]),
       ylim = c(y_range[1],y_range[2]),
       col = colorss,
       pch = shapess,cex=3)         
  abline(v = 0)
  abline(h = 0)
  # radVn <- seq(0, 2 * pi, length.out = 100)
  # lines(sqrt(var(dat_ploMN[, 1]) * hotFisN) * cos(radVn),sqrt(var(dat_ploMN[, 2]) * hotFisN) * sin(radVn))
  lines(xy$x,xy$y)
  legend("topright", legend = legend.nm,  col=uniq.cols,pch=uniq.pchs)
  dev.off()
  
  pdf(file = paste0(outpath,picname,".pdf"),width = 13,height = 11)
  par(mar=c(5, 5, 3, 3)+0.1,font.lab=1,font.axis=1,cex.lab=1.5,cex.axis=1.2,las=1,cex.main = 1.5,xpd=FALSE,tck = 0.01) 
  plot(dat_ploMN[,1:2],main=paste0("Scores (",modelx@typeC,")"),
       xlab = xname,ylab = yname,
       xlim = c(x_range[1],x_range[2]),
       ylim = c(y_range[1],y_range[2]),
       col = colorss,
       pch = shapess,cex=3)  
  abline(v = 0)
  abline(h = 0)
  lines(xy$x,xy$y)
  legend("topright", legend = legend.nm,  col=uniq.cols,pch=uniq.pchs)
  dev.off()
  
  #增加同色label
  png(filename = paste0(outpath,picname,"_label.png"),width = 26,height = 22,units = "cm",res = 300)
  par(mar=c(5, 5, 3, 3)+0.1,font.lab=1,font.axis=1,cex.lab=1.5,cex.axis=1.2,las=1,cex.main = 1.5,xpd=FALSE,tck = 0.01) 
  plot(dat_ploMN[,1:2],main=paste0("Scores (",modelx@typeC,")"),
       xlab = xname,ylab = yname,
       xlim = c(x_range[1],x_range[2]),
       ylim = c(y_range[1],y_range[2]),
       col = colorss,
       pch = shapess,cex=3)  
  text(dat_ploMN,labels = dat_ploMN$name,cex =1,adj = c(0.5,2.2),col = colorss)  
  abline(v = 0)
  abline(h = 0)
  lines(xy$x,xy$y)
  legend("topright", legend = legend.nm,  col=uniq.cols,pch=uniq.pchs)
  dev.off()
  
  
  pdf(file = paste0(outpath,picname,"_label.pdf"),width = 13,height = 11)
  par(mar=c(5, 5, 3, 3)+0.1,font.lab=1,font.axis=1,cex.lab=1.5,cex.axis=1.2,las=1,cex.main = 1.5,xpd=FALSE,tck = 0.01) 
  plot(dat_ploMN[,1:2],main=paste0("Scores (",modelx@typeC,")"),
       xlab = xname,ylab = yname,
       xlim = c(x_range[1],x_range[2]),
       ylim = c(y_range[1],y_range[2]),
       col = colorss,
       pch = shapess,cex=3)  
  text(dat_ploMN,labels = dat_ploMN$name,cex =1,adj = c(0.5,2.2),col = colorss)  
  abline(v = 0)
  abline(h = 0)
  lines(xy$x,xy$y)
  legend("topright", legend = legend.nm,  col=uniq.cols,pch=uniq.pchs)
  dev.off()
  

  if  (str_detect(outpath,"统计分析-spec")){
    outpath_s <- str_replace(outpath,"统计分析-spec","统计分析-spec-ci")
  }else{
    outpath_s <- str_replace(outpath,"统计分析","统计分析-ci")  
  }

  
  xyci <- data.frame()
  for (mm in unique(dat_ploMN$group)){
    res <- filter(dat_ploMN,group == mm) 
    xyci <- rbind(xyci,as.data.frame(dataEllipse(res[,1],res[,2],levels=0.95,draw = FALSE )))
  }
  x_range_ci <- c(-1, 1) * max(1.05*max(abs(xyci$x)), 1.05*max(abs(xy$x)),1.2*max(abs(dat_ploMN[, 1])))
  y_range_ci <- c(-1, 1) * max(1.05*max(abs(xyci$y)), 1.05*max(abs(xy$y)),1.2*max(abs(dat_ploMN[, 2])))
  #ci
  #对每个分组加置信区间
  p <- ggplot(dat_ploMN,aes(x = p1,y = p2))+ geom_point(aes(colour = group,shape = group,size = 14)) 
  p <- p+  stat_ellipse(aes(x = p1, y = p2, fill = group), geom = "polygon", alpha = 0.5,level = 0.95 ,type = "norm",show.legend = FALSE) +  #每组增加置信区间95% norm与MVDA一致
    #geom用于设置填充形状，alpha设置透明度。不设置则为实心填充，遮盖椭圆中的点, levels设置confidence ellipses的置信区间, 在0-1范围内。levels越小椭圆面积越小，涵盖的点越集中。
    scale_colour_manual(values = uniq.cols)+
    scale_shape_manual(values = uniq.pchs)+
    scale_fill_manual(values = uniq.cols)+
    xlim(x_range_ci[1],x_range_ci[2])+
    ylim(y_range_ci[1],y_range_ci[2])+
    theme_bw(base_size = 16)+
    theme(plot.margin = unit(c(1,0.5,0.5,0.5),"cm"),   #上右下左
          panel.grid = element_blank(),
          panel.border=element_rect(colour = "black", fill = NA,size = 1),
          plot.title = element_text(hjust = 0.5,size = 18,face ="bold"),
          axis.ticks.length = unit(-0.15, 'cm'),
          axis.text.x = element_text(colour = "black",vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
          axis.text.y = element_text(colour = "black",angle = 90, hjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
          #axis.text.x = element_text(colour = "black",hjust = 0.5,vjust = -0.5),
          #axis.text.y = element_text(colour = "black",angle = 90,hjust = 0.5,vjust = 2.5),
          legend.text = element_text(size = 13),
          legend.key.size = unit(0.5,"cm")
          #legend.key.size = unit(7, "pt")
    )+
    geom_hline(yintercept = 0)+
    geom_vline(xintercept = 0)+
    labs(x=xname,y=yname,title=paste0("Scores (",modelx@typeC,")"))+
    guides(colour= guide_legend(title = NULL),shape = guide_legend(title = NULL) ,size = FALSE)
  ggsave(filename = paste0(outpath_s,picname,"_ci.png"), p, device = "png", width = 26, height = 18, units = "cm", dpi = 300)
  ggsave(filename = paste0(outpath_s,picname,"_ci.pdf"), p, device = "pdf", width = 13, height = 9, dpi = 300)
  
  #ci_label
  p1 <- p + geom_text(aes(label = name,colour = group),size = 4,vjust = 1.5,hjust = 0.5,show.legend = F)
  ggsave(filename = paste0(outpath_s,picname,"_ci_label.png"), p1, device = "png", width = 26, height = 18, units = "cm", dpi = 300)
  ggsave(filename = paste0(outpath_s,picname,"_ci_label.pdf"), p1, device = "pdf", width = 13, height = 9, dpi = 300)
  #allci (所有sample的置信椭圆和每个group的置信椭圆)
  p2 <- p + geom_path(data = xy,aes(x =x,y =y)) 
  ggsave(filename = paste0(outpath_s,picname,"_allci.png"), p2, device = "png", width = 26, height = 18, units = "cm", dpi = 300)
  ggsave(filename = paste0(outpath_s,picname,"_allci.pdf"), p2, device = "pdf", width = 13, height = 9, dpi = 300)
  #allci_label  (所有sample的置信椭圆和每个group的置信椭圆)
  p3 <- p1 + geom_path(data = xy,aes(x =x,y =y))  
  ggsave(filename = paste0(outpath_s,picname,"_allci_label.png"), p3, device = "png", width = 26, height = 18, units = "cm", dpi = 300)
  ggsave(filename = paste0(outpath_s,picname,"_allci_label.pdf"), p3, device = "pdf", width = 13, height = 9, dpi = 300)
  
  #  #测试ropls作者的置信区间椭圆
  #  hotFisN <- (nrow(ploMN) - 1) * 2 * (nrow(ploMN )^2 - 1) / (nrow(ploMN) * nrow(ploMN) * (nrow(ploMN) - 2)) * qf(0.95, 2, nrow(ploMN) - 2)
  #  radVn <- seq(0, 2 * pi, length.out = 100)
  #  a1 <-sqrt(var(dat_ploMN[, 1]) * hotFisN) * cos(radVn)
  #  a2 <-sqrt(var(dat_ploMN[, 2]) * hotFisN) * sin(radVn)
  #  data_p <- data.frame(x=a1,y = a2)
  # p<-  p + geom_path(aes (x =x,y =y),data = data_p)
  #  
  
  #  #测试dataEllipse画的置信区间椭圆
  #  library(car)
  #  yy <- as.data.frame (dataEllipse(dat_ploMN[,1],dat_ploMN[,2],levels=0.95,draw = FALSE ))
  #  colnames(yy) <- c("x","y")
  #  p +geom_path(aes (x =x,y =y),data = yy)
}

# *******************************************************************************************************************
# 3)Draw_PermData()函数----自定义permutation绘图函数：
# *******************************************************************************************************************
Draw_PermData <- function(modelx = plsda_g,xMNinput = xMN1,permI = n,outpath = Group_path,scaleC = scaleC){
  print("Draw_PermData 函数调用")
  if (file.exists(paste0(picdatapath,"permData_",folders[i,1],"-",modelx@typeC,".xls"))){
    permData<- read.table(file = paste0(picdatapath,"permData_",folders[i,1],"-",modelx@typeC,".xls"),header =T,row.names= 1) 
    sumDF <- getSummaryDF(modelx) 
  }else{
    kfold <- function(x){
      if ( nrow(x) >= 7){
        nn = 7
      }else{
        nn <- nrow(x)
      }
      return(nn)
    }
    claVc <- sort(unique(drop(yMCN)))
    sumDF <- getSummaryDF(modelx)
    permData0 <- data.frame(modelx@summaryDF, sim=1)
    if (is.na(thread)){
      core <- 20
    }else{
      core <- thread
    }
    cl <- makeCluster(core)
    registerDoSNOW(cl)
    pb <- txtProgressBar(min = 0, max = permI+1, style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)
    #循环200次获得"R2Y(cum)", "Q2(cum)"，"Sim"
    system.time({
      result_perm <- foreach(k = 1:permI, .combine = rbind, .options.snow = opts) %dopar% {
        library(ropls)
        yVcn <- drop(modelx@suppLs[["yMCN"]])  #这里考虑不做test的情况
        yPerVcn <- sample(yVcn)
        yPerMCN <- matrix(yPerVcn, ncol = 1)
        rop<- opls(x = xMNinput,y = yPerMCN,predI = sumDF[, "pre"],orthoI = sumDF[, "ort"],testL = FALSE,subset = NULL,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMNinput))
        perOpl<-getSummaryDF(rop)
        # permMN[1 + k, ] <- as.matrix(perOpl)
        # *******************************************************************************************************************
        # 2.1).char2numF()函数----自定义判断y变量变化情况：
        # *******************************************************************************************************************
        claVc <- sort(drop(modelx@suppLs[["yMCN"]]))
        .char2numF <- function(inpMCN,
                               c2nL = TRUE) {
          if(c2nL) {  # c2nL = mode(plsda_g@suppLs[["yMCN"]]) == "character" 即y变量是否为character（组别等）
            outMCN <- inpMCN == claVc[2]
            mode(outMCN) <- "numeric"
          }
          return(outMCN)
        }
        a <- .char2numF(modelx@suppLs[["yMCN"]],c2nL = mode(modelx@suppLs[["yMCN"]]) == "character") #charL = mode(modelx@suppLs[["yMCN"]]) == "character")
        b <- .char2numF(yPerMCN,c2nL = mode(modelx@suppLs[["yMCN"]]) == "character") # charL = mode(modelx@suppLs[["yMCN"]]) == "character")
        # perSimVn[1 + k] <- abs(cor(a[,1], b[,1], use = "pairwise.complete.obs"))
        perSimVn <- abs(cor(a[,1], b[,1], use = "pairwise.complete.obs"))
        res <- data.frame(perOpl, sim=perSimVn)
        # permData[1 + k,] <- cbind(permMN[1 + k, ], sim = perSimVn[1 + k])
        # Sys.sleep(0.2)
        return(res)
      }
      close(pb)
      stopCluster(cl)
    })
    permData <- rbind(permData0,result_perm)
    permData_out <- permData
    permData_out$round <- rownames(permData_out)
    permData_out <- permData_out[,c(ncol(permData_out),1:(ncol(permData_out)-1))]
    write.table(permData_out,paste0(picdatapath,"permData_",folders[i,1],"-",modelx@typeC,".xls"),sep = "\t",row.names = F)
  } 
  #开始绘图
  colnames(permData) <- c("R2X(cum)", "R2Y(cum)", "Q2(cum)", "RMSEE", "pre", "ort", "pR2Y", "pQ2", "sim" )
  R2line <- lm(permData[, "R2Y(cum)"] ~ permData[, "sim"] , data = as.data.frame(permData))
  Q2line <- lm(permData[, "Q2(cum)"]~ permData[, "sim"] , data = as.data.frame(permData)) 
  
  png(filename = paste0(outpath,folders[i,1],"-",modelx@typeC,"-Permutation.png"),width = 26,height = 22,units = "cm",res = 300)
  par(mar=c(5, 3, 3, 3)+0.1,font.lab=1,font.axis=1,cex.lab=1.5,cex.axis=1.2,las=1,cex.main = 1.5,xpd=FALSE,tck = 0.01) 
  plot(
    c(-0.1, 1.1),   #可设置c(min(permData[, "sim"]), 1),
    c(min(permData[, c("R2Y(cum)", "Q2(cum)")]), 1),
    main = paste0("R2 = (0.0,",formatC(confint(R2line)[1,1], digits = 4),")",",Q2 =(0.0, ",formatC(confint(Q2line)[1,1], digits = 4),")"),
    type = "n",
    xlab = paste(permI,"permutations",sumDF[, "pre"],"components",sep = " "),
    ylab = "")
  points(permData[, "sim"], permData[, "Q2(cum)"],
         col = "#102b6a",
         pch = 15,cex = 2.5)
  points(permData[, "sim"], permData[, "R2Y(cum)"],
         col = "#1d953f",
         pch = 19,cex = 2.5)
  abline(h = 0,col = "black")
  abline(v= 0,col = "black")
  legend("bottomright", legend = c("R2Y", "Q2Y"),  col=c("#1d953f","#102b6a"),pch=c(19,15))
  simtemp <- c(0,1)
  R2temp <- c(confint(R2line)[1,1],permData[1, "R2Y(cum)"])
  Q2temp <- c(confint(Q2line)[1,1],permData[1, "Q2(cum)"])
  lines(R2temp ~ simtemp,lty=2,lwd =2)
  lines(Q2temp ~ simtemp,lty=2,lwd =2)
  dev.off()
  
  pdf(file = paste0(outpath,folders[i,1],"-",modelx@typeC,"-Permutation.pdf"),width = 13,height = 11)
  par(mar=c(5, 3, 3, 3)+0.1,font.lab=1,font.axis=1,cex.lab=1.5,cex.axis=1.2,las=1,cex.main = 1.5,xpd=FALSE,tck = 0.01) 
  plot(
    c(-0.1, 1.1),   #可设置c(min(permData[, "sim"]), 1),
    c(min(permData[, c("R2Y(cum)", "Q2(cum)")]), 1),
    main = paste0("R2 = (0.0,",formatC(confint(R2line)[1,1], digits = 4),")",",Q2 =(0.0, ",formatC(confint(Q2line)[1,1], digits = 4),")"),
    type = "n",
    xlab = paste(permI,"permutations",sumDF[, "pre"],"components",sep = " "),
    ylab = "")
  points(permData[, "sim"], permData[, "Q2(cum)"],
         col = "#102b6a",
         pch = 15,cex = 2.5)
  points(permData[, "sim"], permData[, "R2Y(cum)"],
         col = "#1d953f",
         pch = 19,cex = 2.5)
  abline(h = 0,col = "black")
  abline(v= 0,col = "black")
  legend("bottomright", legend = c("R2Y", "Q2Y"),  col=c("#1d953f","#102b6a"),pch=c(19,15))
  simtemp <- c(0,1)
  R2temp <- c(confint(R2line)[1,1],permData[1, "R2Y(cum)"])
  Q2temp <- c(confint(Q2line)[1,1],permData[1, "Q2(cum)"])
  lines(R2temp ~ simtemp,lty=2,lwd =2)
  lines(Q2temp ~ simtemp,lty=2,lwd =2)
  dev.off()
}
#####
Draw_PermDatass <- function(modelx = plsda_g,xMNinput = xMN1,permI = n,outpath = Group_path,scaleC = scaleC){
  print("Draw_PermDatass 函数调用")
  print(paste0(picdatapath,"permData_","DELE-QC","-",modelx@typeC,".xls"))
  if (file.exists(paste0(picdatapath,"permData_","DELE-QC","-",modelx@typeC,".xls"))){

    permData<- read.table(file = paste0(picdatapath,"permData_","DELE-QC","-",modelx@typeC,".xls"),header =T,row.names= 1) 
    sumDF <- getSummaryDF(modelx) 
  }else{
    print("不存在")
    kfold <- function(x){
      if ( nrow(x) >= 7){
        nn = 7
      }else{
        nn <- nrow(x)
      }
      return(nn)
    }
    claVc <- sort(unique(drop(yMCN)))
    sumDF <- getSummaryDF(modelx)
    permData0 <- data.frame(modelx@summaryDF, sim=1)
    if (is.na(thread)){
      core <- 20
    }else{
      core <- thread
    }
    cl <- makeCluster(core)
    registerDoSNOW(cl)
    pb <- txtProgressBar(min = 0, max = permI+1, style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)
    #循环200次获得"R2Y(cum)", "Q2(cum)"，"Sim"
    system.time({
      result_perm <- foreach(k = 1:permI, .combine = rbind, .options.snow = opts) %dopar% {
        library(ropls)
        yVcn <- drop(modelx@suppLs[["yMCN"]])  #这里考虑不做test的情况
        yPerVcn <- sample(yVcn)
        yPerMCN <- matrix(yPerVcn, ncol = 1)
        rop<- opls(x = xMNinput,y = yPerMCN,predI = sumDF[, "pre"],orthoI = sumDF[, "ort"],testL = FALSE,subset = NULL,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMNinput))
        perOpl<-getSummaryDF(rop)
        # permMN[1 + k, ] <- as.matrix(perOpl)
        # *******************************************************************************************************************
        # 2.1).char2numF()函数----自定义判断y变量变化情况：
        # *******************************************************************************************************************
        claVc <- sort(drop(modelx@suppLs[["yMCN"]]))
        .char2numF <- function(inpMCN,
                               c2nL = TRUE) {
          if(c2nL) {  # c2nL = mode(plsda_g@suppLs[["yMCN"]]) == "character" 即y变量是否为character（组别等）
            outMCN <- inpMCN == claVc[2]
            mode(outMCN) <- "numeric"
          }
          return(outMCN)
        }
        a <- .char2numF(modelx@suppLs[["yMCN"]],c2nL = mode(modelx@suppLs[["yMCN"]]) == "character") #charL = mode(modelx@suppLs[["yMCN"]]) == "character")
        b <- .char2numF(yPerMCN,c2nL = mode(modelx@suppLs[["yMCN"]]) == "character") # charL = mode(modelx@suppLs[["yMCN"]]) == "character")
        # perSimVn[1 + k] <- abs(cor(a[,1], b[,1], use = "pairwise.complete.obs"))
        perSimVn <- abs(cor(a[,1], b[,1], use = "pairwise.complete.obs"))
        res <- data.frame(perOpl, sim=perSimVn)
        # permData[1 + k,] <- cbind(permMN[1 + k, ], sim = perSimVn[1 + k])
        # Sys.sleep(0.2)
        return(res)
      }
      close(pb)
      stopCluster(cl)
    })
    permData <- rbind(permData0,result_perm)
    permData_out <- permData
    permData_out$round <- rownames(permData_out)
    permData_out <- permData_out[,c(ncol(permData_out),1:(ncol(permData_out)-1))]
    write.table(permData_out,paste0(picdatapath,"permData_","DELE-QC","-",modelx@typeC,".xls"),sep = "\t",row.names = F)
  }

  #开始绘图
  colnames(permData) <- c("R2X(cum)", "R2Y(cum)", "Q2(cum)", "RMSEE", "pre", "ort", "pR2Y", "pQ2", "sim" )
  R2line <- lm(permData[, "R2Y(cum)"] ~ permData[, "sim"] , data = as.data.frame(permData))
  Q2line <- lm(permData[, "Q2(cum)"]~ permData[, "sim"] , data = as.data.frame(permData)) 
  
  png(filename = paste0(outpath,"DELE-QC","-",modelx@typeC,"-Permutation.png"),width = 26,height = 22,units = "cm",res = 300)
  par(mar=c(5, 3, 3, 3)+0.1,font.lab=1,font.axis=1,cex.lab=1.5,cex.axis=1.2,las=1,cex.main = 1.5,xpd=FALSE,tck = 0.01) 
  plot(
    c(-0.1, 1.1),   #可设置c(min(permData[, "sim"]), 1),
    c(min(permData[, c("R2Y(cum)", "Q2(cum)")]), 1),
    main = paste0("R2 = (0.0,",formatC(confint(R2line)[1,1], digits = 4),")",",Q2 =(0.0, ",formatC(confint(Q2line)[1,1], digits = 4),")"),
    type = "n",
    xlab = paste(permI,"permutations",sumDF[, "pre"],"components",sep = " "),
    ylab = "")
  points(permData[, "sim"], permData[, "Q2(cum)"],
         col = "#102b6a",
         pch = 15,cex = 2.5)
  points(permData[, "sim"], permData[, "R2Y(cum)"],
         col = "#1d953f",
         pch = 19,cex = 2.5)
  abline(h = 0,col = "black")
  abline(v= 0,col = "black")
  legend("bottomright", legend = c("R2Y", "Q2Y"),  col=c("#1d953f","#102b6a"),pch=c(19,15))
  simtemp <- c(0,1)
  R2temp <- c(confint(R2line)[1,1],permData[1, "R2Y(cum)"])
  Q2temp <- c(confint(Q2line)[1,1],permData[1, "Q2(cum)"])
  lines(R2temp ~ simtemp,lty=2,lwd =2)
  lines(Q2temp ~ simtemp,lty=2,lwd =2)
  dev.off()
  
  pdf(file = paste0(outpath,"DELE-QC","-",modelx@typeC,"-Permutation.pdf"),width = 13,height = 11)
  par(mar=c(5, 3, 3, 3)+0.1,font.lab=1,font.axis=1,cex.lab=1.5,cex.axis=1.2,las=1,cex.main = 1.5,xpd=FALSE,tck = 0.01) 
  plot(
    c(-0.1, 1.1),   #可设置c(min(permData[, "sim"]), 1),
    c(min(permData[, c("R2Y(cum)", "Q2(cum)")]), 1),
    main = paste0("R2 = (0.0,",formatC(confint(R2line)[1,1], digits = 4),")",",Q2 =(0.0, ",formatC(confint(Q2line)[1,1], digits = 4),")"),
    type = "n",
    xlab = paste(permI,"permutations",sumDF[, "pre"],"components",sep = " "),
    ylab = "")
  points(permData[, "sim"], permData[, "Q2(cum)"],
         col = "#102b6a",
         pch = 15,cex = 2.5)
  points(permData[, "sim"], permData[, "R2Y(cum)"],
         col = "#1d953f",
         pch = 19,cex = 2.5)
  abline(h = 0,col = "black")
  abline(v= 0,col = "black")
  legend("bottomright", legend = c("R2Y", "Q2Y"),  col=c("#1d953f","#102b6a"),pch=c(19,15))
  simtemp <- c(0,1)
  R2temp <- c(confint(R2line)[1,1],permData[1, "R2Y(cum)"])
  Q2temp <- c(confint(Q2line)[1,1],permData[1, "Q2(cum)"])
  lines(R2temp ~ simtemp,lty=2,lwd =2)
  lines(Q2temp ~ simtemp,lty=2,lwd =2)
  dev.off()
}
#==============================================================================================
#=========================================#总PCA包含QC#========================================
print("all pca qc")
func_attribute <- function(x){
  print("1")
  Rshape <- rbind(unique(as.numeric(x[,2])),c(15:25,1:14)) %>% t() %>% as.data.frame()
  print("2")
  shapelist <- Rshape$V2[as.numeric(x[,2])]
  print("3")
  attribute_QC <- data.frame(x,shape = shapelist,color = colpalette[as.numeric(x[,2])],check.names = FALSE)  #sample,group,shape,col
  print("4")
  attribute_QC$color <- as.vector(attribute_QC$color)
  print("5")
  return(attribute_QC)
}

attribute_QC <- func_attribute(samDF_QC)

attribute <- func_attribute(samDF)

print("opls function beging!!!")
#print(head(xMN_QC))
compute_pcaQC <- opls(x = xMN_QC,
                      predI = NA,     # 选择预测成分数predI，PCA and PLS(-DA)默认NA自动选择； OPLS(-DA)，通常为1 
                      orthoI = 0,     # 正交主成分数，PCA and PLS(-DA)默认为0，其他为OPLS(-DA)，仅限OPLS(-DA)设置为NA自动选择(最多九个)
                      testL = FALSE,scaleC= scaleC,plotL = FALSE,crossvalI = kfold(xMN_QC))
print("opls ending!!")
if (getSummaryDF(compute_pcaQC)$pre == 1){
  compute_pcaQC  <- opls(xMN_QC,  predI = 2,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL = FALSE,crossvalI = kfold(xMN_QC))
  cat("PCA-QC主成分人为增加至2\n", file= paste0(Ionpath,"预警信息.txt"),append = TRUE)
}else{
  compute_pcaQC  <- compute_pcaQC
}

Draw_score(modelx = compute_pcaQC,picname = "QC",xnumb = m,ynumb = n,outpath = Ionpath,appearance = attribute_QC)
Draw_score(modelx = compute_pcaQC,picname = "QC",xnumb = m,ynumb = n,outpath = Ionpath_s,appearance = attribute_QC)
#modC_pcaQC <-compute_pcaQC@typeC                # 可以得到计算类型
#sumDF_pcaQC <- getSummaryDF(compute_pcaQC)      # R2X(cum)等信息，pre主成分数
#desMC_pcaQC <- compute_pcaQC@descriptionMC      # 模型概况，样本数
#modelDF_pcaQC <- compute_pcaQC@modelDF          # 每个主成分的R2X等信息
#scoreMN_pcaQC <- getScoreMN(compute_pcaQC)      # score图
#loadingMN_pcaQC <- getLoadingMN(compute_pcaQC)  # loading图  loading信息用不到
#输出信息R2Q2
out_pcaQC <- data.frame(Type = compute_pcaQC@typeC ,
                        A = getSummaryDF(compute_pcaQC)$pre,
                        N = compute_pcaQC@descriptionMC[1],
                        "R2X(cum)" = getSummaryDF(compute_pcaQC)$`R2X(cum)`, 
                        "R2Y(cum)"="-", "Q2(cum)"="-", 
                        Title = "QC",stringsAsFactors = F ) #A主成分数，N样本数
#==============================================================================================
#=========================================#HotellingsT2 of all samples#========================
#==================#Default is to display from the first to the last component#================
#Hotelling's T2 for the selected range of components. 
#It is a distance measure of how far away an observation is from the center of a model hyperplane.
#For OPLS/O2PLS the range is locked to using first predictive to last Orthogonal in X.
print("scoreMN_pcaQC tu huizhi")
scoreMN_pcaQC <- getScoreMN(compute_pcaQC)      # score图
tavg <- mean(scoreMN_pcaQC)
Sta2 <- apply(scoreMN_pcaQC,2,var)
T2 <- apply(scoreMN_pcaQC,1,function(x){
  t2 <- c()
  for(z in 1: length(x)) {
    t2 <- c(t2,(x[z] -tavg)^2/Sta2[z])
  }
  sumt2 <- sum(t2)
  return(sumt2)
})
#99%置信区间 ok
pre_numb <- getSummaryDF(compute_pcaQC)$pre
sample_numb <- nrow(scoreMN_pcaQC)
T2Crit <- pre_numb *(sample_numb-1) /(sample_numb - pre_numb)*qf(0.99, pre_numb, sample_numb - pre_numb)#A(N - 1) / (N - A) *F(α，A,N-A)
if (sample_numb < 50) {
  autow <- 20 
} else {
  autow <- sample_numb*0.3 
}

ylabname <-  paste0("T2range[1-",pre_numb,"]")
ylabname <- str_replace_all(ylabname, " ", "")
plot_T2 <- data.frame(name = rownames(scoreMN_pcaQC),T2 = T2 ) 

print("page of 700")
##09.02新增
if(file.exists("newname.xlsx")){

  newname1 <- read.xlsx("newname.xlsx", rowNames = F, check.names = F)[,1:2]
  Name1 <- melt(newname1, id = colnames(newname1)[1])
  inputname1 <- dplyr::select(Name1, colnames(Name1)[1], value) %>% filter(value != "")
  names(inputname1) <- c("name", "group")
  inputname1 <- inputname1[order(inputname1$group),] #01.07  #保证同一组在表单排序在一起
}else{

  inputname1 <- inputname
}
if ("QC" %in% inputname$group){
  inputname1 <- rbind(filter(inputname1, group != "QC"), filter(inputname1, group == "QC")) 
}
print("jiancha jieshu 708")
# samDF_T2 <- inputname1
# attribute_T2 <- attribute_QC[attribute_QC$group %in% inputname1$group,]


# plot_T2 <- merge(plot_T2,attribute_T2[,c(1,4)],by = "name")
# match_T2 <- match(inputname1$name,plot_T2$name)
# plot_T2 <- plot_T2[match_T2,] 
# plot_T2$name <- factor(plot_T2$name, levels = plot_T2$name)
# ##以上09.02小修
# print("720")
# pT2 <- ggplot(plot_T2,aes(x = name,y = T2, group =1))+ 
#   geom_line(color = plot_T2$color)+
#   ylim(0 ,1.2*max(T2Crit,max(T2)) )+
#   theme_bw(base_size =  11)+
#   theme(#panel.grid = element_blank(),
#     panel.grid.major.x = element_blank(),
#     panel.border=element_rect(colour = "black", fill = NA,size = 1),
#     plot.title = element_text(hjust = 0.5),
#     axis.ticks.length = unit(-0.15, 'cm'),
#     axis.text.x = element_text(colour = "black",angle = 90,vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
#     axis.text.y = element_text(colour = "black",margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
#     #axis.text.x = element_text(colour = "black", angle = 90,hjust =-1.5,vjust = 0.5), #
#     #axis.text.y = element_text(colour = "black", hjust = -0.5,vjust = 0.5),
#     axis.title.x = element_text(size = 12),
#     axis.title.y = element_text(size = 12),
#     legend.key.size = unit(0.5,"cm")
#   )+
#   #geom_hline(yintercept = 0)+
#   geom_hline(yintercept = T2Crit,lty =2, colour = "red")+
#   geom_text(aes(x =0, y = T2Crit, label = 'T2Crit(99%)'),hjust = 0,vjust = 1,size = 3)+
#   labs(x= "Obs ID (Primary)",y=ylabname,size = 10)  
# ggsave(filename = paste0(Ionpath,"Hotelling-s T2Range Line Plot.png"), pT2 , device = "png", width = autow, height = 13, units = "cm", dpi = 300)
# print("huitu jieshu 743")
#==============================================================================================
#=========================================#MCC of QC#==========================================02.13新增
print("745")
MCCdata <- alldata_QC[,colnames(alldata_QC) %in% inputname[inputname$group== "QC",]$name]
#print(MCCdata)
xMN_MCC <- t(MCCdata)
print("748")


compute_pcaMCC <- opls(x = xMN_MCC,
                       predI = NA,     # 选择预测成分数predI，PCA and PLS(-DA)默认NA自动选择； OPLS(-DA)，通常为1 
                       orthoI = 0,     # 正交主成分数，PCA and PLS(-DA)默认为0，其他为OPLS(-DA)，仅限OPLS(-DA)设置为NA自动选择(最多九个)
                       testL = FALSE,scaleC= scaleC,plotL = FALSE,crossvalI = kfold(xMN_MCC))
print("753")
if (getSummaryDF(compute_pcaMCC)$pre == 1){
  compute_pcaMCC <- opls(xMN_MCC,  predI = 2,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL = FALSE,crossvalI = kfold(xMN_MCC))
}else{
  compute_pcaMCC  <- compute_pcaMCC
}
scoreMN_pcaMCC <- getScoreMN(compute_pcaMCC)      # score图
sd_MCC <- sd(scoreMN_pcaMCC[,1],na.rm = TRUE)     #第一主成分绘图
plot_MCC <- data.frame(name = rownames(scoreMN_pcaMCC),t = scoreMN_pcaMCC[,1]) #第一主成分绘图
pp <- ggplot(plot_MCC,aes(x = name,y = t))+ 
  geom_point(size = 4,colour = "#1d953f",pch = 16)+
  ylim(min(-3*sd_MCC,1.2*min(scoreMN_pcaMCC[,1])) ,max(3*sd_MCC,1.2*max(scoreMN_pcaMCC[,1])))+
  theme_bw(base_size = 12)+
  theme(panel.grid = element_blank(),
        panel.border=element_rect(colour = "black", fill = NA,size = 1),
        plot.title = element_text(hjust = 0.5),
        axis.ticks.length = unit(-0.15, 'cm'),
        axis.text.x = element_text(colour = "black",angle = 90,vjust = 0.5,margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
        axis.text.y = element_text(colour = "black",margin = unit(c(0.3, 0.3, 0.3, 0.3), 'cm')),
        #axis.text.x = element_text(colour = "black",size = 10, angle = 90,hjust =1,vjust = 0.5), #
        #axis.text.y = element_text(colour = "black",size = 10),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        legend.key.size = unit(0.5,"cm")
  )+
  geom_hline(yintercept = 0)+
  geom_hline(yintercept = 3*sd_MCC,lty =2, colour = "red")+
  geom_hline(yintercept = 2*sd_MCC,lty =2, colour = "orange")+
  geom_hline(yintercept = -2*sd_MCC,lty =2, colour = "orange")+
  geom_hline(yintercept = -3*sd_MCC,lty =2, colour = "red")+
  geom_text(aes(x = 0, y = 3*sd_MCC, label = '3 std.dev.'),hjust = 0,vjust = 1,size = 3)+
  geom_text(aes(x = 0, y = 2*sd_MCC, label = '2 std.dev.'),hjust = 0,vjust = 1,size = 3)+
  geom_text(aes(x = 0, y = -2*sd_MCC, label = '-2 std.dev.'),hjust = 0,vjust = 1,size = 3)+
  geom_text(aes(x = 0, y = -3*sd_MCC, label = '-3 std.dev.'),hjust = 0,vjust = 1,size = 3)+
  labs(x= "Obs ID (Primary)",y= "t[1]",size = 7)  #主成分可改
ggsave(filename = paste0(Ionpath,"MCC.png"), pp, device = "png", width = autow, height = 13, units = "cm", dpi = 300)
#细节待确认（是否默认第一主成分，是否采用标准化后的结果，再找几个项目测试）

#================================================================================================
#=========================================#总PCA不包含QC#========================================
print("794")

compute_pca <- opls(x = xMN,
                    predI = NA,     
                    orthoI = 0,    
                    testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN))
if (getSummaryDF(compute_pca)$pre == 1){
  compute_pca  <- opls(xMN,  predI = 2,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL = FALSE,crossvalI = kfold(xMN))
  cat("PCA-DELEQC主成分人为增加至2\n", file= paste0(Ionpath,"预警信息.txt"),append = TRUE)
}else{
  compute_pca  <- compute_pca
}
Draw_score(modelx = compute_pca,picname = "DELE-QC",outpath = Ionpath,appearance = attribute)
Draw_score(modelx = compute_pca,picname = "DELE-QC",outpath = Ionpath_s,appearance = attribute)
out_pca <- data.frame(Type = compute_pca@typeC,
                      A = getSummaryDF(compute_pca)$pre,
                      N = compute_pca@descriptionMC[1],
                      "R2X(cum)" = getSummaryDF(compute_pca)$`R2X(cum)`, 
                      "R2Y(cum)"="-", "Q2(cum)"="-", 
                      Title = "dele-QC" ,stringsAsFactors = F) 

############ 相应添加plsda分析
#y变量
    print("892")
    yyMCN <- matrix(samDF[,"group"], ncol = 1, dimnames = list(rownames(xMN),"group" ))

    fit1 <- try(plsda_sg <- opls(x = xMN,y = yyMCN,predI = NA,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN)),silent = TRUE) 
    if('try-error' %in% class(fit1)){#判断是否建模成功
      plsda_sg <- opls(x = xMN,y = yyMCN,predI = 2,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN))
      cat(paste0(folders[i,1],"-PLSDA","第一预测主成分非显著，人为定为2\n"), file= paste0(Ionpath,"预警信息.txt"),append = TRUE)
    }else{
      if (getSummaryDF(plsda_sg)$pre == 1){#判断自动得到的预测主成分数，为1则手动增加至2
        plsda_sg <- opls(x = xMN,y = yyMCN,predI = 2,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN))
        cat(paste0(folders[i,1],"-PLSDA","预测主成分人为增加至2\n"), file= paste0(Ionpath,"预警信息.txt"),append = TRUE)
      }else{
        plsda_sg <- plsda_sg
      }
    }
    Draw_score(modelx = plsda_sg,picname =  paste0("DELE-QC","-PLS-DA"),outpath = Ionpath,appearance = attribute)
    Draw_score(modelx = plsda_sg,picname =  paste0("DELE-QC","-PLS-DA"),outpath = Ionpath_s,appearance = attribute)
    yMCN = yyMCN
    Draw_PermDatass(modelx = plsda_sg,xMNinput = xMN,permI = 200,scaleC = scaleC,outpath = Ionpath)
    print("#############  over !!!!!")
    
    out_plsda_sg <- data.frame(Type = plsda_sg@typeC,A = getSummaryDF(plsda_sg)$pre,
                              N = plsda_sg@descriptionMC[1],
                              "R2X(cum)" = getSummaryDF(plsda_sg)$`R2X(cum)`, 
                              "R2Y(cum)"=getSummaryDF(plsda_sg)$`R2Y(cum)` , 
                              "Q2(cum)"=getSummaryDF(plsda_sg)$`Q2(cum)`, 
                              Title = "DELE-QC") 

    OUT1 <- rbind(out_pcaQC,out_pca,out_plsda_sg,stringsAsFactors = F) 
    colnames(OUT1) <- c("Type","A","N","R2X(cum)","R2Y(cum)",	"Q2(cum)","Title")
    write.xlsx(OUT1,paste0(Statpath,"/R2 Q2",ION,".xlsx"))
    #############################################
    allVIP_plsda <- getVipVn(plsda_sg)
    print(head(allVIP_plsda),3)
    alltestvip <- data.frame(name = names(allVIP_plsda), allVIP_plsda)

    wb2 = createWorkbook()
    addWorksheet(wb2,sheetName="all",gridLines=TRUE)
    writeData(wb2,sheet="all",alltestvip,colNames=TRUE,rowNames=FALSE)
    saveWorkbook(wb2,paste0(Statpath,"/all_vip.xlsx"),overwrite=TRUE)
    #print(VIP_plsda)
#################### plsda添加结束
#================================================================================================
#=========================================#循环处理各个组别#=====================================
print("819")
wb1 <- createWorkbook()
# 在一个表中添加allvip
  # addWorksheet(wb1, sheetName = "AllSampleDeleQC",gridLines = TRUE)
  # #addStyle(wb1,sheet=sheetname,sty,cols = 1:ncol(testvip),rows = 1:nrow(testvip),gridExpand = TRUE)
  # writeData(wb1,sheet="AllSampleDeleQC",allVIP_plsda,colNames=TRUE,rowNames=FALSE)
  # setColWidths(wb1, sheet="AllSampleDeleQC", cols =1:4, widths = "auto")
  # saveWorkbook(wb1,paste0(Statpath,"/VIP",ION,".xlsx"),overwrite =TRUE)
##############################
for (i in (1:nrow(folders))){
  print(folders[i,1])
  tab <- str_replace_all(folders[i,1],"\\s","-")
  
  tab <- unlist(strsplit(as.character(tab),"_vs_|\\|",perl = TRUE))  
  temp_folder <- gsub("\\|", "_", folders[i,1])
  Group_path <- paste0(Ionpath,temp_folder,"/")
  dir.create(Group_path)
  Group_path_ci <- paste0(Ionpath_ci,temp_folder,"/")
  dir.create(Group_path_ci)
  
  Group_path_s <- paste0(Ionpath_s,temp_folder,"/")
  dir.create(Group_path_s)
  
  
  Group_path_s_ci <- paste0(Ionpath_s_ci,temp_folder,"/")
  dir.create(Group_path_s_ci)
  
  
  xMN_all <- t(xMN_QC)
  expr <-c(1:nrow(xMN_all))

  for(j in (1:length(tab))){  #01.07
    data_clu<- xMN_all[,as.vector(inputname[which(inputname$group == tab[j]),1])] 
    expr <-data.frame(expr,data_clu,stringsAsFactors=FALSE,check.names=F)

  }
  xMN1 <- t(subset(expr,select = -expr)) #以下02.18更新

  #group1data <- inputname[inputname$name %in% rownames(xMN1),] %>% filter(group %in% tab)
  group1data <- filter(inputname,group %in% tab)
  match_sample1 <- match(rownames(xMN1),group1data$name)
  group1data <- group1data[match_sample1,] #保证samDF1和xMN1样本顺序一致
  samDF1 <- data.frame(group1data)
  samDF1$name <- factor(samDF1$name,levels = unique(samDF1[,1]))
  samDF1$group <-factor(samDF1$group,levels= tab) #以上02.18更新
  check <- intersect(tab,levels(samDF1$group))
  if(length(check) != length(tab))  {
    stop(paste0("--------Error!!!!",folders[i,1]," not all sample greped, check your newnames$group----------"))
  }
  attribute_g <- func_attribute(samDF1) #默认绿色方形，蓝色圆形
  attribute_g_s <- filter(attribute_QC,group %in% unique(samDF1[,2]))
  attribute_g_s$group <- factor(attribute_g_s$group,levels = tab)
  attribute_g_s$name <- factor(attribute_g_s$name,levels = unique(samDF1$name))
  attribute_g_s <- left_join(samDF1,attribute_g_s,by = c("name","group"))
  # 1.PCA
  # ***************************************************************************************************
  print("863")
  #print(xMN1)
  #print(xMN1$"cinnavalininate")
  pca_g <- opls(x = xMN1,predI = NA,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN1)) 
  if (getSummaryDF(pca_g )$pre == 1){
    pca_g  <- opls(x = xMN1,predI = 2,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN1)) 
    cat(paste0(folders[i,1],"-PCA","主成分人为增加至2\n"), file= paste0(Ionpath,"预警信息.txt"),append = TRUE)
  }else{
    pca_g  <- pca_g
  }
  out_pca_g <- data.frame(Type = pca_g@typeC ,
                          A = getSummaryDF(pca_g)$pre,
                          N =pca_g@descriptionMC[1],
                          "R2X(cum)" = getSummaryDF(pca_g)$`R2X(cum)`,
                          "R2Y(cum)"="-", 
                          "Q2(cum)"="-", 
                          Title = folders[i,1],stringsAsFactors = F) 
  nname <- foldersall[i]  #foldersall <- gsub("\\|", "_", folders[,1]) 
  Draw_score(modelx = pca_g,picname =  paste0(nname,"-PCA"),outpath =Group_path,appearance = attribute_g) 
  Draw_score(modelx = pca_g,picname =  paste0(nname,"-PCA"),outpath = Group_path_s,appearance = attribute_g_s) 
  #测试用，ropls包出图形式
  # plot(pca_g, typeVc ="x-score", parAsColFcVn = samDF1$group,parCexN = 0.8, parCompVi = c(1, 2), 
  #      parDevNewL = TRUE,parEllipsesL = FALSE, parLabVc =NA, parTitleL = TRUE,
  #      file.pdfC = paste0(Ionpath,folders[i,1],"-PCA.pdf"),.sinkC = NULL) 
  
  
  if (length(tab) ==2 & nrow(xMN1)>=6){       #仅两两比较进行PLSDA OPLSDA分析,且样本总数≥6
    
    # 2.PLS-DA group
    # *****************************************************************************************************
    #y变量
    # print("892")
    # yMCN <- matrix(samDF1[,"group"], ncol = 1, dimnames = list(rownames(xMN1),"group" ))
    # ##
    # fit1 <- try(plsda_g <- opls(x = xMN1,y = yMCN,predI = NA,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN1)),silent = TRUE) 
    # if('try-error' %in% class(fit1)){#判断是否建模成功
    #   plsda_g <- opls(x = xMN1,y = yMCN,predI = 2,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN1))
    #   cat(paste0(folders[i,1],"-PLSDA","第一预测主成分非显著，人为定为2\n"), file= paste0(Ionpath,"预警信息.txt"),append = TRUE)
    # }else{
    #   if (getSummaryDF(plsda_g)$pre == 1){#判断自动得到的预测主成分数，为1则手动增加至2
    #     plsda_g <- opls(x = xMN1,y = yMCN,predI = 2,orthoI = 0,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN1))
    #     cat(paste0(folders[i,1],"-PLSDA","预测主成分人为增加至2\n"), file= paste0(Ionpath,"预警信息.txt"),append = TRUE)
    #   }else{
    #     plsda_g <- plsda_g
    #   }
    # }
    # Draw_score(modelx = plsda_g,picname =  paste0(folders[i,1],"-PLS-DA"),outpath = Group_path,appearance = attribute_g)
    # Draw_score(modelx = plsda_g,picname =  paste0(folders[i,1],"-PLS-DA"),outpath = Group_path_s,appearance = attribute_g_s)
    # Draw_PermData(modelx = plsda_g,xMNinput = xMN1,permI = 200,scaleC = scaleC)
    
    # out_plsda_g <- data.frame(Type = plsda_g@typeC,A = getSummaryDF(plsda_g)$pre,
    #                           N = plsda_g@descriptionMC[1],
    #                           "R2X(cum)" = getSummaryDF(plsda_g)$`R2X(cum)`, 
    #                           "R2Y(cum)"=getSummaryDF(plsda_g)$`R2Y(cum)` , 
    #                           "Q2(cum)"=getSummaryDF(plsda_g)$`Q2(cum)`, 
    #                           Title = folders[i,1]) 
    # VIP_plsda <- getVipVn(plsda_g)
    # 3.1 OPLS-DA group
    # *****************************************************************************************************
    print("918")
    print(head(xMN1))
    print(dim(xMN1))
    print(yMCN)
    yMCN <- matrix(samDF1[,"group"], ncol = 1, dimnames = list(rownames(xMN1),"group" ))
    fit2 <- try(opls(x = xMN1,y = yMCN,predI = 1,orthoI = NA,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN1)),silent = TRUE) 
    if('try-error' %in% class(fit2)){
      oplsda_g <- opls(x = xMN1,y = yMCN,predI = 1,orthoI = 1,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN1))
      cat(paste0(folders[i,1],"-OPLSDA","正交主成分人为定为1\n"), file= paste0(Ionpath,"预警信息.txt"),append = TRUE)
    }else{
      oplsda_g <- opls(x = xMN1,y = yMCN,predI = 1,orthoI = NA,testL = FALSE,scaleC= scaleC,plotL =FALSE,crossvalI = kfold(xMN1))
    }
    Draw_score(modelx = oplsda_g,picname =  paste0(folders[i,1],"-OPLS-DA"),outpath =Group_path,appearance = attribute_g)
    Draw_score(modelx = oplsda_g,picname =  paste0(folders[i,1],"-OPLS-DA"),outpath =Group_path_s,appearance = attribute_g_s)
    Draw_PermData(modelx = oplsda_g,xMNinput = xMN1,permI = 200,scaleC = scaleC)
    
    out_oplsda_g <- data.frame(Type =oplsda_g@typeC,
                               A = paste(getSummaryDF(oplsda_g)$pre,
                                         getSummaryDF(oplsda_g)$ort,sep ="+"), 
                               N = oplsda_g@descriptionMC[1],
                               "R2X(cum)" = getSummaryDF(oplsda_g)$`R2X(cum)`, 
                               "R2Y(cum)"=getSummaryDF(oplsda_g)$`R2Y(cum)` ,
                               "Q2(cum)"=getSummaryDF(oplsda_g)$`Q2(cum)`,
                               Title = folders[i,1]) 
    # 3.2 OPLS-DA VIP
    # *****************************************************************************************************
    print("939")
    preVipVn <- getVipVn(oplsda_g) 
    orthoVipVn <- getVipVn(oplsda_g, orthoL = TRUE) 
    wMN <- oplsda_g@weightMN 
    tMN <- oplsda_g@scoreMN
    pMN <- oplsda_g@loadingMN
    toMN <- oplsda_g@orthoScoreMN 
    poMN <- oplsda_g@orthoLoadingMN
    cMN <- oplsda_g@cMN
    coMN <- oplsda_g@coMN
    sxpVn <- sapply(1:ncol(tMN),
                    function(h)
                      sum(drop(tcrossprod(tMN[, h], pMN[, h])^2)))
    sxpCumN <- sum(sxpVn)
    sxoVn <- sapply(1:ncol(toMN),
                    function(h)
                      sum(drop(tcrossprod(toMN[, h], poMN[, h])^2)))
    sxoCumN <- sum(sxoVn)
    ssxCumN <- sxpCumN + sxoCumN
    sypVn <- sapply(1:ncol(tMN),
                    function(h)
                      sum(drop(tcrossprod(tMN[, h], cMN[, h])^2)))
    sypCumN <- sum(sypVn)
    syoVn <- sapply(1:ncol(toMN),
                    function(h)
                      sum(drop(tcrossprod(toMN[, h], coMN[, h])^2)))
    syoCumN <- sum(syoVn)
    ssyCumN <- sypCumN + syoCumN
    kpN <- nrow(wMN) / (sxpCumN / ssxCumN + sypCumN / ssyCumN)
    koN <- nrow(wMN) / (sxoCumN / ssxCumN + syoCumN / ssyCumN)
    K <- nrow(wMN) 
    VIPtotal  = sqrt(((orthoVipVn)^2 / koN + (preVipVn)^2 /kpN)/2*K) #VIPtotalal计算公式
    
    #vip输出到同一个表
    #testvip <- data.frame(orthVIP= orthoVipVn, predVIP =preVipVn,VIPtotal=VIPtotal,VIP_plsda = VIP_plsda)
    #testvip <- data.frame(VIP_oplsda=VIPtotal,VIP_plsda = VIP_plsda)
    testvip <- data.frame(VIP_oplsda=VIPtotal)#,VIP_plsda = VIP_plsda)
    #按name排序
    testvip <- data.frame(name = rownames(testvip),testvip)
    #testvip <- testvip [order(testvip$name),] #06.24考虑到脂质PRM重名，取消排序
    
    #sheetname <- as.character(folders[i,1]) #01.07
    sheetname <- sheetnames[i]
    sty <- createStyle(fontName = sheetname, fontSize = 10)
    addWorksheet(wb1, sheetName = sheetname,gridLines = TRUE)
    addStyle(wb1,sheet=sheetname,sty,cols = 1:ncol(testvip),rows = 1:nrow(testvip),gridExpand = TRUE)
    writeData(wb1,sheet=sheetname,testvip,colNames=TRUE,rowNames=FALSE)
    setColWidths(wb1, sheet=sheetname, cols =1:4, widths = "auto")
    saveWorkbook(wb1,paste0(Statpath,"/VIP",ION,".xlsx"),overwrite =TRUE)
    
    #OUT2 <- rbind(out_pca_g,out_plsda_g,out_oplsda_g,stringsAsFactors = T)
    OUT2 <- rbind(out_pca_g,out_oplsda_g,stringsAsFactors = T)
  }else{
    OUT2 <- out_pca_g   
  }
  colnames(OUT2) <- c("Type","A","N","R2X(cum)","R2Y(cum)",	"Q2(cum)","Title") 
  OUT <- paste0(Statpath,"/R2 Q2",ION,".xlsx")
  if(file.exists(OUT)){
    OUT0 <- read.xlsx(OUT)
    Finalout <- rbind(OUT0,OUT2)
  }
  write.xlsx(Finalout,paste0(Statpath,"/R2 Q2",ION,".xlsx")) 
  
}

print("MVDA DONE over")
