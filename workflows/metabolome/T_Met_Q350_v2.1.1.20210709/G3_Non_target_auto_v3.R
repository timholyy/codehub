Arg <- commandArgs(T)
path <- as.character(Arg[1])
pairornot <- as.numeric(Arg[2])
project <- as.character(tolower(Arg[3]))
#addLoging("yushiyan","luzhenyu")
#样本类型 1:固体solid；2:液体liquid；3:细胞cell；
target_pro <- c("s", "l","n")
types <- grep(project, target_pro)
Unit <- c("ng/g", "ng/mL", "pg")
UNION = Unit[types]

options(stringsAsFactors = FALSE)
if (!require("pacman")){
  install.packages("pacman", dep=TRUE, repos='https://mirrors.tuna.tsinghua.edu.cn/CRAN/')
  if(!require("pacman")){
    stop("安装失败")
  }
}
print("/database/metabolome/code_Version2/Extract/1.Non_tar_auto_v2.R")
p_load(openxlsx, stringr, dplyr, RMySQL, reshape2, ggplot2)
setwd(path)
#输出格式设置
sty <- createStyle(fontName = "Arial", fontSize = 10)
stytitle <- createStyle(fontSize = 10, fontName = "Arial",textDecoration = "bold", halign = "left", fgFill = "#CCCCCC")

#差异标色
sty_color1 <- createStyle(fgFill = "yellow")
sty_color2 <- createStyle(fgFill = "#7EC0EE")

# oneway判断是否有两组至少两个通道有值
pan <- function(x){
  num <- length(x) - sum(is.na(x))
  if(num >= 2){
    return(na.omit(x))
  }else{
    return(na.omit(x))
  }
}

# 区分上下调
myupdown <- function(x){
  if (x > 1) {
    return("up")
  } else {
    return("down")
  }
}

# output KEGG txt
keg.list <- function(x, path, filename){
  file <- paste(path, filename, sep = "/")
  if(file.exists(file)){
    if(file.info(file)$size != 0){
      x1 <- read.table(file, header = F, stringsAsFactors = F, sep = "\t", quote = "")
      Output <- union(x1[,1], x)
    }else Output <- x
  }else Output <- x
  write.table(Output, file, col.names = F, row.names = F, sep = "\t", quote = F)
}
######## data.Extract function
data.Extract <- function(dat, Group){
  print(head(dat))
  colnames(dat)[1] = "Name"
  
  tab <- unlist(strsplit(as.character(Group), "_vs_|\\|", perl = TRUE))
  folder <- gsub('\\|', '_', Group)
  #ion = dat$polarity[1]
  
  # 1.txt提取
  outpath_clu <- paste(folder, paste("Cluster", "Q350", sep = "-"), sep = "/")
  if(!dir.exists(outpath_clu)) dir.create(outpath_clu)
  print(head(dat))  
  print(tab)

  if(length(tab) == 2){
    #data_sig <- dat[!is.na(dat$Name) & dat$VIP > 1 & dat$pvalue< 0.05,]
    data_sig <- dat[!is.na(dat$Name)  & dat$pvalue< 0.05,]
  }else{
    #data_sig <- dat[!is.na(dat$Name) &  dat$`ANOVA p value` < 0.05,]
    data_sig <- dat[!is.na(dat$Name) &  dat$pvalue < 0.05,]
  } 

  data_clu <- data.frame(Name = data_sig$Name)
  for(j in 1:length(tab)){
    data_clu <- data.frame(data_clu, data_sig[, colnames(data_sig) %in% inputname[which(inputname$group == tab[j]),1]], check.names = F)
  }
      print(paste(outpath_clu, "1.txt", sep = "/"))
  data_clu = data_clu[!duplicated(data_clu$Name),]
  write.table(data_clu, file = paste(outpath_clu, "1.txt", sep = "/"), row.names = F, quote = F, sep = "\t")
  
  # KEGG数据提取
  print("KEGG数据提取！！！！！！！！beging") 
  outpath_keg <- paste0(folder, "/KEGG")
  if(!dir.exists(outpath_keg)) dir.create(outpath_keg)
  
  if(length(tab) == 2){
    data_kegg <- select(data_sig, Name, MEAN, FC = 'Foldchange', 'pvalue')
    
    META_UP <- data_kegg[data_kegg$FC > 1,]$Name
    META_DOWN <- data_kegg[data_kegg$FC < 1,]$Name
    
    keg.list(META_UP, path = outpath_keg, filename = "META_up.txt")
    keg.list(META_DOWN, path = outpath_keg, filename = "META_down.txt")
  }else{
    data_kegg <- select(data_sig, Name, MEAN, 'p-value' = 'pvalue')
  } 
  
  META_diff <- data_kegg$Name
  keg.list(META_diff, path = outpath_keg, filename = "diff.txt")
  write.table(data_kegg, file = paste(outpath_keg, paste0("info-", "Q350", ".txt"), sep = "/"), row.names = F, quote = F, sep = "\t")
  
  if(file.exists(paste0(outpath_keg, "/info-Q350.txt"))){
    #input1 <- read.table(paste0(outpath_keg, "/info-neg.txt"), sep = "\t", header = TRUE, encoding = 'UTF-8', check.names = F, stringsAsFactors = FALSE, quote = "")
    input2 <- read.table(paste0(outpath_keg, "/info-Q350.txt"), sep = "\t", header = TRUE, encoding = 'UTF-8', check.names = F, stringsAsFactors = FALSE, quote = "")
    #data <- rbind(input1, input2)
    data <- input2
    data1 <- data %>% group_by(Name) %>% arrange(desc(MEAN))
    data_temp <- data1
    data_temp$Name <- tolower(data_temp$Name)
    index <- duplicated(data_temp$Name)
    data1$Name[index] <- NA
    data1 <- data1[order(data1$Name), -2]
    data_out <- data1[!is.na(data1$Name),]
    write.table(data_out, paste(outpath_keg, "info-diff.txt", sep = "/"), col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
  }
  
  # Volcano
  if(length(tab) == 2){
    outpath_vol <- paste0(folder, "/Volcano-", "Q350")
    if(!dir.exists(outpath_vol)) dir.create(outpath_vol)
    data_vol <- select(dat, FC = 'Foldchange', Pvalue = 'pvalue')
    data_vol <- na.omit(data_vol)
    write.csv(data_vol, file = paste(outpath_vol, "diff.csv", sep = "/"), row.names = F)
    write.table(paste(tab, collapse = '_vs_'),
                file = paste(outpath_vol, "groupname.txt", sep = "/"),
                row.names = F, col.names = F, quote = F, sep = "\t")
  }
}
##############################################################################
#10.28新增以Name匹配HMDB,C号化合物分类，亚细胞定位
# database <- read.table("D:\\Commoncodes\\Commoncodes\\03.Non-targeted\\Non-targeted-Routine\\metabo_HMDB_database.txt",sep="\t",header = T,na.strings = "NA",strip.white = TRUE,stringsAsFactors = F,quote = "",fileEncoding = "UTF-8")
con <- dbConnect(MySQL(),
                 host = '47.103.69.42',
                 username = 'apt',
                 password = 'sibs',
                 dbname = 'Meta_database')
dbSendQuery(con,'SET NAMES gbk')
database <- dbGetQuery(con, "select * from HMDB;")
database$name <- iconv(database$name,"WINDOWS-1252","UTF-8")
colnames(database)[2] <- "KEGG.ID"
database$name <- tolower(database$name)
colnames(database)[1] <- "lowername"
dbDisconnect(con)  # 断开数据库的连接

# 比较组，用于tab
groupvs <- read.table("groupvs.txt", header = FALSE, sep = "\t", quote = "") #用于统计分析计算
groupvs <- as.vector(groupvs[, 1])

# sheetname:用于写入excel工作簿sheetname
if(all(nchar(groupvs) < 31)){
  sheetname <- groupvs
}else{
  sheetname <- as.vector(read.table("tempname.txt", header = FALSE, sep = "\t", quote = "")[, 1])
}

# regroup or not
if(file.exists("newname.xlsx")){
  newname <- read.xlsx("newname.xlsx", rowNames = F, check.names = F)
  Name <- melt(newname, id = colnames(newname)[1])
  inputname <- select(Name, colnames(Name)[1], value) %>% filter(value != "")
  names(inputname) <- c("name", "group")
  inputname <- rbind(filter(inputname, group != "QC"), filter(inputname, group == "QC"))
  ## 把QC的组放到了下面进行后期分析
}else{
  DATA <- read.csv("pos-dele-iso.csv", sep = ",", check.names = F)
  samplename <- colnames(DATA)[grep("-\\d+$", colnames(DATA))]
  inputname <- data.frame(name = samplename, group = str_remove(samplename, "-\\d+$"))
}

dir.create("报告及附件/")

# QCRSD frequency distribution histogram
QCgeombar = function(QC_curve,QCPath){

  ngood = nrow(QC_curve[QC_curve$QCRSD<0.3,])
  nall = nrow(QC_curve)
  goodper = round((ngood/nall)*100,2)
  annowd = paste0("Probability of QCRSD less than 0.3:\n",goodper,"(%)")
  p = ggplot(QC_curve,aes(x=QCRSD))+geom_bar(stat="bin",bins = 10)+
      theme_bw() + 
    theme(panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank(),
          panel.border = element_blank(),
          axis.line=element_line(size=0.4,colour="black"),
          axis.text.x=element_text(colour="black",size = 10), 
          axis.text.y=element_text(colour="black",size = 10), 
          axis.title.x=element_text(size = 12), 
          axis.title.y=element_text(size = 12)
          #plot.title = element_text(size = 11, hjust=0.5),
    )+
    geom_vline(xintercept = 0.3,lty =2, colour = "grey")+
    annotate("text", x=3, y=90, label=annowd, alpha=.5,size=3)+
    ylab("count of peaks") +
    xlab("RSD") 

  ggsave(file = paste0(QCPath,"/QCRSD_curve",".png"),p,width=10,height=10,units = "cm",dpi=300)

}


#新增QCPath ----------
QCPath <- paste0(path,"/报告及附件/附件2 Result/01. QC/")
dir.create(QCPath, recursive = T,showWarnings = F)
# 生成代谢物定性定量结果表
#ionlist <- c("pos","neg")
#ionlist <- c("pos")
#wb <- createWorkbook()
#wb1 <- createWorkbook()
#for (i in 1:length(ionlist)){
  #ion <- ionlist[i]
  #file <- tolower(paste0(ion, "-dele-iso.csv"))
  print("a")
  file <- "file12.xls"
  print("b")
  #data <- read.csv(file, sep=",", header=TRUE, encoding='UTF-8', check.names=F, stringsAsFactors = FALSE, na.strings = 0)
  #data <- read.xlsx(xlsxFile = file, sheet = 1, colNames = T,check.names = F)
  #data <- read.table(file,header=T,check.names=F,sep="\t")
  data <- read.csv(file,header=T,sep="\t",check.names=FALSE)
  colnames(data)[1] <- "name"
  data <- subset(data, data$name!="")
  print("c")
  #新增QCRSD_curve
  QC_curve <- dplyr::select(data,name,contains("RSD",ignore.case = T))
  colnames(QC_curve)[2] <- "QCRSD"
  print("d")
  # 此处插入一个QCRSD的频率分布直方图
  QCgeombar(QC_curve,QCPath)
  # q()

  # QC_curve$QCRSD <- QC_curve$QCRSD*100
  # print(head(QC_curve))
  # pdata<-table(QC_curve$QCRSD)
  # print(head(pdata))
  # pframe<-data.frame(as.numeric(names(pdata)),as.numeric(pdata))
  # colnames(pframe)<-c("QCRSD","num")
  # rankData<-pframe[order(pframe[,1],decreasing=F),] # 根据 RSD进行排序
  # mulData<-data.frame()
  # sum=0
  # for(i in 1:nrow(rankData)){
  #   sum=sum+rankData[i,2]  # 进行第二列的累积
  #   row=cbind(rankData$QCRSD[i],sum)
  #   mulData=rbind(mulData,row)
  # }       # 进行排序后的累积 - 第二列
  # colnames(mulData)<-c("QCRSD","num")
  # curve_Data <-data.frame(RSD =mulData$QCRSD,PER =mulData$num/sum*100)
  # print(head(curve_Data))
  # print(dim(curve_Data))

  # #pc <- ggplot(curve_Data, aes(x = RSD, y = PER))+
  # pc <- ggplot(curve_Data)+
  #   #geom_point() +geom_smooth
  #   geom_bar(aes(x=RSD),stat="bin",bins=10)+
  #   geom_line(aes(x = RSD, y = PER),colour = "orange",size = 0.5) +
    
  #   #geom_smooth(aes(x = RSD, y = PER),colour = "orange",size = 0.5,method='lm',formula=y~I(poly(x,20))) +
  #   scale_x_continuous(breaks = c(0,30,50,100,200))+
  #   theme_bw() + 
  #   theme(panel.grid.major = element_blank(), 
  #         panel.grid.minor = element_blank(),
  #         panel.border = element_blank(),
  #         axis.line=element_line(size=0.4,colour="black"),
  #         axis.text.x=element_text(colour="black",size = 10), 
  #         axis.text.y=element_text(colour="black",size = 10), 
  #         axis.title.x=element_text(size = 12), 
  #         axis.title.y=element_text(size = 12)
  #         #plot.title = element_text(size = 11, hjust=0.5),
  #   )+
  #   geom_vline(xintercept = 30,lty =2, colour = "grey")+
  #   ylab("% of peaks") +
  #   xlab("RSD (%)") 
  # print(QCPath)
  # ggsave(file = paste0(QCPath,"QCRSD_curve",".png"),pc,width = 10, height = 10, units = "cm",dpi=300)
  # q()
 # 累积曲线绘图结束
 ######################################################################################################
  #hits.forward_zhumetlib <- data$hits.forward_zhumetlib
  #hits.forward_metlinlib <- data$hits.forward_metlinlib
  #hits.forward_zhumetlib[hits.forward_zhumetlib==""] <- hits.forward_metlinlib[hits.forward_zhumetlib==""]
  #hits.forward_zhumetlib2 <- str_replace_all(hits.forward_zhumetlib, ";.*", "")
  #
  #temp1 <- c("", "", "", "")
  #temp1 <- as.data.frame(t(temp1))
  #
  #hits.forward <- data.frame()
  #for (i in 1 : length(hits.forward_zhumetlib2)){
  #  if (hits.forward_zhumetlib2[i]!=""){
  #    tmp <- unlist(str_match_all(hits.forward_zhumetlib2[i], "\\{.*?\\}"))
  #    tmp <- str_replace_all(tmp,"[\\{\\}]", "")
  #    hits.forward <-rbind(hits.forward, as.data.frame(t(tmp)))
  #  }
  #  else{
  #    hits.forward <-rbind(hits.forward, temp1)
  #  }
  #}
  #colnames(hits.forward) <- c("score", "adduct", "Name", "labid")
  #
  #First3data <- data.frame(data$name, data$mzmed, data$rtmed)
  #colnames(First3data) <- c("ID", "m/z", "rt(s)")
  #
  #expr <- data[,match(unique(inputname$name), colnames(data))]
  #expr <- expr[,-c(grep("QC[-\\.]+\\d+$", colnames(expr), fixed=FALSE))]
  #QC <-data[,c(grep("QC[-\\.]+\\d+$", colnames(data), fixed=FALSE))]
  #MEAN <- rowMeans(expr, na.rm = T)
  #tmprawdata <- data.frame(First3data, hits.forward, expr, QC, MEAN, check.names = F)
  #
  #rawdata <- as.data.frame(tmprawdata %>% group_by(Name) %>% arrange(desc(score), desc(MEAN)), check.name=F)
  #rawdata$Name2 <- tolower(rawdata$Name)
  #index <- duplicated(rawdata$Name2)
  #rawdata$Name[index] <- NA
  #rawdata$adduct[index] <- NA
  #rawdata[rawdata==""] <- NA
  #
  #rawdata <- rawdata[order(rawdata$Name),]
  #rawdata <- select(rawdata, -c('labid', 'MEAN', 'Name2'))
  #
  #
  #rawdata$lowername <-  tolower(rawdata$Name)
  #rawdata <- left_join(rawdata, database, by ="lowername")
  #rawdata <-rawdata[,-(ncol(rawdata)-7)]
  #
  #addWorksheet(wb, sheet = ion, gridLines = TRUE)
  #writeData(wb, sheet = ion, rawdata, colNames=TRUE, rowNames=FALSE)
  #
  #rawdata <- rawdata %>% select(-score)
  #sty <- createStyle(fontName = "Arial", fontSize = 10)
  #addWorksheet(wb1, sheet = ion, gridLines = TRUE)
  #addStyle(wb1, sheet = ion, sty, cols = 1:(ncol(rawdata)+1),
  #         rows = 1:(nrow(rawdata)+1), gridExpand = TRUE)
  #writeData(wb1, sheet = ion, rawdata, colNames=TRUE, rowNames=FALSE)
  #setColWidths(wb1, sheet = ion, cols = 1:ncol(rawdata), widths = "auto")
  #
#}
#saveWorkbook(wb, "附件1_代谢物定性定量结果表_SCORE.xlsx", overwrite =TRUE) # 包括score值
#saveWorkbook(wb1, "报告及附件/附件1_代谢物定性定量结果表.xlsx", overwrite =TRUE)


Non_tar_step1 <- function(ion){
  MVDApath <- paste0(path,"/统计分析/")
  #MVDApath1 <- paste0(MVDApath,"SIMCAP-",toupper(ion),"/")
  if(!file.exists("significanceA.txt")&!file.exists("significanceB.txt")){
    file.copy(paste0(MVDApath,"QC.png"),QCPath)
    #file.rename(paste0(QCPath,"QC.png"), paste0(QCPath,"QC-",toupper(ion),".png"))
    file.copy(paste0(MVDApath,"MCC.png"),QCPath)
    #file.rename(paste0(QCPath,"MCC.png"), paste0(QCPath,"MCC-",toupper(ion),".png"))
    file.copy(paste0(MVDApath,"MultiScatter.png"),QCPath)
    file.copy(paste0(MVDApath,"Hotelling-s T2Range Line Plot.png"),QCPath)
    #file.rename(paste0(QCPath,"Hotelling-s T2Range Line Plot.png"), paste0(QCPath,"/Hotelling-s T2Range Line Plot-",toupper(ion),".png"))
    
    MVDApath2 <- paste0(path,"/报告及附件/附件2 Result/03. Multivariate Statistical Analysis/") 
    dir.create(MVDApath2,recursive = T,showWarnings = F)
    #MVDApath3 <- paste0(MVDApath2,"SIMCAP-",toupper(ion),"/")
    #dir.create(MVDApath3,recursive = T,showWarnings = F)
    
    file.copy(paste0(MVDApath,list.files(MVDApath,include.dirs = TRUE)),MVDApath2)
    #file.remove(dir(path= MVDApath2,pattern = "^pic.*"),recursive=T)
    setwd(MVDApath2)
    file.remove("pic_OPLSDA.xlsx","pic_PCA.xlsx","pic_PLSDA.xlsx")
    file.copy(paste0(MVDApath,list.files(MVDApath,include.dirs = TRUE)),MVDApath2)
    setwd(MVDApath2)
    file.remove("预警信息.txt","Hotelling-s T2Range Line Plot.png","MCC.png")
    setwd(path)
  }
  print("move file over!!!!!!!!!!")
  #data <- read.xlsx('附件1.xlsx', sheet = 1, check.names = FALSE, na.strings = c('NA', '0'))

  file <- "file12.xls"

  #data <- read.table(file,header=T,check.names=F,sep="\t")

  data <- read.csv(file,header=T,sep="\t",check.names=FALSE)


  wb2 <- createWorkbook()
  for(i in seq(length(groupvs))){
    print(paste0(i, ".", groupvs[i]))
    
    folder <- gsub('\\|', '_', groupvs[i])
    dir.create(folder)
    tab <- unlist(strsplit(as.character(groupvs[i]), "_vs_|\\|", perl = TRUE))
    
    file2 <- paste0(MVDApath,"/VIP.xlsx")
    ## 01. QC文件操作****************
    if(!file.exists("significanceA.txt")&!file.exists("significanceB.txt")){
      MVDApath_group <- paste0(MVDApath, folder,"/")
      MVDApath2_group <- paste0(MVDApath2, folder,"/")
      dir.create(MVDApath2_group,recursive = T)
      file.copy(paste(MVDApath_group, list.files(MVDApath_group,include.dirs = TRUE),sep = ""),MVDApath2_group)
    }
    print("page 321")
    # data_tab:该比较组涉及的样品
    data_tab <- seq(nrow(data))
    Replicated <- c()
    for (j in 1:length(tab)) {
      Replicated <- c(Replicated, sum(colnames(data) %in% inputname[which(inputname$group == tab[j]),1]))
      data_tab <- data.frame(data_tab,data[, colnames(data) %in% inputname[which(inputname$group == tab[j]),1]],
                             stringsAsFactors = FALSE, check.names = FALSE)
    }

    data_tab <- subset(data_tab, select = -data_tab)
    #print("xxxxxxxxxxxxxxx1")
    #print(head(data_tab))
    #data_tab <- as.numeric(unlist(data_tab))
    #print(dim(data_tab))
    #data_tab = as.data.frame(data_tab)
    
    MEAN <- rowMeans(data_tab, na.rm = TRUE)
    # 读取外部pvalue
    outfiles <- list.files(path = folder, pattern = "xlsx", full.names = TRUE)
    if("TRUE" %in% grepl("\\~\\$",outfiles)){
      outfiles <- outfiles[-grep("^\\~\\$", outfiles)] #删去打开excel时产生的临时文件
    }
    
    if(length(tab) == 2){
      outpfile <- outfiles[grep(paste0("Q350", "/significance"), outfiles)]
    }else outpfile <- outfiles[grep(paste0("Q350", "/twoway"), outfiles)]
    print("page 341!!!!!!!!!!!")
    OUTP <- FALSE
    if(length(outpfile) != 0){
      print("xxxxxxx===0")
      outp_data <- read.xlsx(outpfile, check.names = F)
      Index <- match(data$ID, outp_data$ID)
      outp_data <- outp_data[Index,]
      out_pvalue <- outp_data[,ncol(outp_data)]
      OUTP <- TRUE
    }
    
    pvalue <- c()
    if(length(tab) == 2){
      print("page 354")
      Foldchange <- c()
      for(m in seq(nrow(data))){
        A1 <- as.numeric(data[m, colnames(data) %in% inputname[which(inputname$group == tab[1]),1]])
        A2 <- as.numeric(data[m, colnames(data) %in% inputname[which(inputname$group == tab[2]),1]])
        if(sum(is.na(A1)) < ceiling(Replicated[1]/2) && sum(is.na(A2)) < ceiling(Replicated[2]/2)){
          Foldchange[m] <- c(mean(A1, na.rm = TRUE) / mean(A2, na.rm = TRUE))
          if(OUTP){
            pvalue[m] <- out_pvalue[m]
          }else{

            if(pairornot == 0){
              pvalue[m] <- c(t.test(A1, A2, alternative = "two.side", var.equal = TRUE)$p.value)
            }else pvalue[m] <- c(t.test(A1, A2, alternative = "two.side", var.equal = TRUE, paired = TRUE)$p.value)
          }
        }else{
          pvalue[m] <- 1
          Foldchange[m] <- NA
        }
      }

      print("page 373!!!")
      sigsig<- data.frame(Foldchange, pvalue, MEAN)
      rawdata1 <- cbind(data, sigsig)
      #colnames(rawdata1)[1] = "ID"
      print("page 376!!!!!")
      data1 <- read.xlsx(xlsxFile = file2, sheet = sheetname[i], colNames = T, check.names = F)
      dataVIP <- data.frame(Name = data1[,1], VIP = data1$VIP_oplsda)
      #dataVIP <- data.frame(ID = data1[,1], VIP = data1[,4])
      print("page 380 !!!!!!!")

      rawdata1 <- merge(rawdata1, dataVIP, by = "Name")
      print("page 385 !!!!!!!!!!")
      difflist <- rep("-",nrow(rawdata1))
      #difflist[which(rawdata1$VIP > 1 & rawdata1$pvalue < 0.1)] = "diff"
      difflist[which(rawdata1$pvalue < 0.05)] = "diff"
      rawdata1$diff = difflist
      print("page 388")
      #rawdata1$diff <- as.factor(ifelse(!is.na(rawdata1$Name) & rawdata1$VIP > 1 & rawdata1$pvalue < 0.1, "diff", NA))
    }else{
      print("page 391!!!")
        post_hoc <- c()
        log_data_tab <- log2(data_tab)
        for(m in 1:nrow(log_data_tab)){
          x <- c()
          A <- c()
          num <- 0
          for (j in seq(length(tab))){
            sample_data <- log_data_tab[, colnames(log_data_tab) %in% inputname[which(inputname$group == tab[j]),1]][m,]
            gp<-pan(as.numeric(sample_data))
            if(length(gp) >= 2){
              num = num+1
              x <- c(x, gp)
              A <- c(A, rep(tab[j], length(gp)))
            }
          }
          if(num >= 2){
            A <- factor(A)
            lamp <- data.frame(x, A)
            lamp.acv <- aov(x ~ A, data = lamp)
            a <- summary(lamp.acv)
            pvalue[m] <- a[[1]]$`Pr(>F)`[1]
            post <- TukeyHSD(lamp.acv)
            result <- ""
            if(OUTP) pvalue[m] <- out_pvalue[m]

            for(n in 1:nrow(post$A)){
              if(post$A[n, 4] < 0.05){
                result <- paste(result, row.names(post$A)[n], sep = ";")
              }
            }
          }else pvalue[m] <- 1

          if(result == "" | pvalue[m] > 0.05){
            post_hoc[m] <- "/"
          }else{
            post_hoc[m] <- substring(result, 2)
          }
      }
      sigsig<- data.frame(pvalue, MEAN, post_hoc)
      rawdata1 <- cbind(data, sigsig)
      rawdata1$diff <- as.factor(ifelse(!is.na(rawdata1$Name) & rawdata1$pvalue < 0.05, "diff", NA))
    }

    #####################################################################

    rawdata1 <- rawdata1[order(rawdata1$Name),]
    sty <- createStyle(fontName = "Arial", fontSize = 10)
    
    addWorksheet(wb2, sheet = sheetname[i], gridLines = TRUE)
    addStyle(wb2, sheet = sheetname[i], sty, cols = 1:(ncol(rawdata1)+1),
             rows = 1:(nrow(rawdata1)+1), gridExpand = TRUE)
    writeData(wb2, sheet = sheetname[i], rawdata1, colNames = TRUE, rowNames = FALSE)
    setColWidths(wb2, sheet = sheetname[i], cols = 1:ncol(rawdata1), widths = "auto")
  }
 saveWorkbook(wb2, paste("Q350", ".xlsx", sep = ""), overwrite = TRUE)
  print("vip over")
}
print("page 450!!!!!!!!!!!")
Non_tar_step2 <- function(condition = FALSE){
  if(condition){

  	#wb3 <- createWorkbook()
    wb4 <- createWorkbook()
    # 添加总表：
    dataraw <- read.csv(file,header=T,sep="\t",check.names=FALSE)
    addWorksheet(wb4,sheet="all",gridLines=TRUE)
    writeData(wb4,sheet="all",dataraw,colNames=TRUE,rowNames=FALSE)
    for(i in seq(length(groupvs))){
      print(paste0(i, ".", groupvs[i]))
      folder <- gsub('\\|', '_', groupvs[i])
      data_neg <- read.xlsx(xlsxFile = "Q350.xlsx", sheet = i, colNames = T,check.names = F)
      #data_pos <- read.xlsx(xlsxFile = "pos.xlsx", sheet = i, colNames = T,check.names = F)
      colnames(data_neg)[1] = "Name"

      print("Extract_beging  !!!!!!")
      data.Extract(dat = data_neg, Group = groupvs[i])
      print("Extract_endding !!!!!!!")
      #data.Extract(dat = final_data_pos, Group = groupvs[i])
      
      # Metabolites.txt
      tab <- unlist(strsplit(as.character(groupvs[i]), "_vs_|\\|", perl = TRUE))
      #sig_data <- data_neg[data_neg[,grep("p-?\\s?value", colnames(data_neg))] < 0.1,]
      sig_data <- data_neg[data_neg[,grep("p-?\\s?value", colnames(data_neg))] < 0.05,]
      #if(length(tab) == 2) sig_data <- sig_data[sig_data$VIP > 1,]

      
      #check_File <- sig_data %>% group_by(Name) %>% arrange(desc(pvalue), desc(VIP))
      check_File <- sig_data %>% group_by(Name) %>% arrange(desc(pvalue))
      check_File2 <- data_neg %>% group_by(Name) %>% arrange(desc(diff))
      #print(dim(check_File2))
      print("XXXXXXXXXXXX")
      #len3 <- nrow(check_File[check_File$pvalue<0.05 & check_File$VIP >1,])
      len3 <- nrow(check_File[check_File$diff=="diff",])
      #  len4 <- nrow(final_data_neg[!is.na(final_data_neg$Name) & final_data_neg$`p-value` >= 0.05 & final_data_neg$`p-value`<0.1 & final_data_neg$VIP >1,])
      index <- duplicated(tolower(check_File$Name))
      check_File$Name[index] <- NA
      #check_File$adduct[index] <- NA
      check_File <- check_File[order(check_File$Name),]
      
      Metabolites <- data.frame(Name = check_File$Name)
      for(j in 1:length(tab)){
        Metabolites <- data.frame(Metabolites, check_File[, colnames(check_File) %in% inputname[which(inputname$group == tab[j]),1]], check.names = F)
      }
      Metabolites <- Metabolites %>% filter(Name != "")
      
      write.table(Metabolites, paste0(folder, "/Metabolites.txt"), sep = "\t", quote = F, row.names = F)
      write.table(check_File, paste0(folder, "/checkFile.txt"), sep = "\t", quote = F, row.names = F, na = "")
      write.table(data_neg, paste0(folder, "/checkFile_all.txt"), sep = "\t", quote = F, row.names = F, na = "")
      
      #pos1 <- final_data_pos[!is.na(final_data_pos$sig),]; neg1 <- final_data_neg[!is.na(final_data_neg$sig),]
      #pos2 <- final_data_pos[is.na(final_data_pos$sig),]; neg2 <- final_data_neg[is.na(final_data_neg$sig),]
      #pos2 <- pos2[order(pos2$Name),]; neg2 <- neg2[order(neg2$Name),]
      #
      #final_pos <- rbind(pos1, pos2); final_neg <- rbind(neg1, neg2)
      #final_pos <- final_pos %>% select(-c(score, MEAN, diff, sig, polarity))
      #final_neg <- final_neg %>% select(-c(score, MEAN, diff, sig, polarity))
      
      #addWorksheet(wb3, sheet = sheetname[i], gridLines = TRUE)
      #addStyle(wb3, sheet = sheetname[i], sty, cols = 1:(ncol(final_pos)+1), rows = 1:(nrow(final_pos)+1), gridExpand = TRUE)
      #addStyle(wb3, sheet = sheetname[i], stytitle, cols = 1:ncol(final_pos), rows = 1, gridExpand = TRUE)
      #if(len1!=0 & len2==0){
      #  addStyle(wb3, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len1+1), gridExpand = TRUE,stack=TRUE)
      #}
      #if(len1==0&len2!=0){
      #  addStyle(wb3, sheet=sheetname[i], sty_color2, cols = 2:3,rows = 2:(len2+1), gridExpand = TRUE,stack = TRUE)
      #}
      #if(len1!=0&len2!=0){
      #  addStyle(wb3, sheet = sheetname[i], sty_color1, cols = 2:3,rows = 2:(len1+1), gridExpand = TRUE,stack = TRUE)
      #  addStyle(wb3, sheet = sheetname[i], sty_color2, cols = 2:3,rows = (len1+2):(len2+len1+1), gridExpand = TRUE,stack=TRUE)
      #}
      #writeData(wb3, sheet = sheetname[i], final_pos, colNames = TRUE, rowNames = FALSE)
      #setColWidths(wb3, sheet = sheetname[i], cols = 1:ncol(final_pos), widths = "auto")

      # diff wb2 final_neg
      addWorksheet(wb4, sheet = sheetname[i], gridLines = TRUE)
      addStyle(wb4, sheet = sheetname[i], sty, cols = 1:(ncol(check_File)+1), rows = 1:(nrow(check_File)+1), gridExpand = TRUE)
      addStyle(wb4, sheet = sheetname[i], stytitle, cols = 1:ncol(check_File), rows = 1, gridExpand = TRUE)
      #if(len3!=0 & len4==0){
      addStyle(wb4, sheet=sheetname[i], sty_color1, cols = 2:5,rows = 2:(len3+1), gridExpand = TRUE, stack=TRUE)
      #}
      #if(len3==0 & len4!=0){
      #  addStyle(wb4, sheet=sheetname[i], sty_color2, cols = 2:3,rows = 2:(len4+1), gridExpand = TRUE, stack=TRUE)
      #}
      #if(len3!=0 & len4!=0){
      #  addStyle(wb4, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len3+1), gridExpand = TRUE,stack=TRUE)
      #  addStyle(wb4, sheet=sheetname[i], sty_color2, cols = 2:3,rows = (len3+2):(len4+len3+1), gridExpand = TRUE, stack = TRUE)
      #}
      check_File2$UNION = rep(UNION,nrow(check_File2))
      writeData(wb4, sheet = sheetname[i], check_File2, colNames=TRUE, rowNames=FALSE)
      setColWidths(wb4, sheet = sheetname[i], cols= 1:ncol(check_File), widths = "auto")
    }
    #saveWorkbook(wb3, "附件1_样本POS_定性.xlsx", overwrite = TRUE)
    saveWorkbook(wb4, "附件1_样本_定性.xlsx", overwrite = TRUE)
  }
}
Non_tar_step1(ion="neg")
#Non_tar_step1('neg')
Non_tar_step2(condition = file.exists("Q350.xlsx"))
print("step2 over......................")

xlsx_path <- paste0(path,"/报告及附件/附件2 Result/04. Difference Analysis/")
dir.create(xlsx_path,recursive = T,showWarnings = F)
file.copy(paste0(path,"/附件1_样本_定性.xlsx"),xlsx_path)
#file.copy(paste0(path,"/附件1_样本NEG_定性.xlsx"),xlsx_path)
print("progress over !!!!!!!!!!!")
