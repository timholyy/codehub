# 12.30 修复pos、neg差异表单颜色标反的bug
# 01.02 将alldata_QC转换成数值型
# 01.09 没有newname时整理inputname，读取csv文件里增加sep = ","，防止串行
# 02.12 增加undiff功能
# 02.17 print增加打印序号
# 02.17 修复tmp bug
# 02.18 修复neg_undiff表标色bug
# 02.20 将metabo_HMDB_database从mysql中读入，取消绝对路径使用
# 03.05 修复当组数过多时，无法连接mysql数据库的bug
# 03.05 修复oneway non_tar_step2中，未删除sig列的bug
# 03.19 修复oneway比较组位于groupvs非末尾时，会占用VIP表sheet序号，改为sheet = sheetname[i]
# 04.09 oneway增加post_hoc
# 04.30 Metabolites与checkfile
# 05.13 可外部读取twoway p值
# 05.19 增加提取16s-非靶代谢联合中，代谢数据Metabolites_16s
Arg <- commandArgs(T)
path <- as.character(Arg[1])
setwd(path)

options(warn =-1)
options(stringsAsFactors = FALSE)
if (!require("pacman")){
  install.packages("pacman", dep=TRUE, repos='https://mirrors.tuna.tsinghua.edu.cn/CRAN/')
  if(!require("pacman")){
    stop("安装失败")
  }
}
p_load(openxlsx, stringr, dplyr, RMySQL, reshape2)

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

keg.extract <- function(data, folder, ion, ttest = T){
  outpath_keg <- paste0(folder, "/KEGG")
  if(!dir.exists(outpath_keg)) dir.create(outpath_keg, recursive = T)
  
  dat <- subset(data, description != "")
  if(ttest){
    data_keg <- data_frame(description = dat$description,
                           mean = dat$MEAN,
                           FC = dat$`Fold change`,
                           "p-value" = dat$`p-value`)
    META_UP <- data_keg[data_keg$FC > 1,]$description
    META_DOWN <- data_keg[data_keg$FC < 1,]$description
    
    keg.list(META_UP, path = outpath_keg, filename = "META_up.txt")
    keg.list(META_DOWN, path = outpath_keg, filename = "META_down.txt")
  }else{
    data_keg <- data_frame(description = dat$description,
                           mean = dat$MEAN,
                           "p-value" = dat$`ANOVA p value`)
  }
  META <- data_keg$description
  keg.list(META, path = outpath_keg, filename = "diff.txt")
  write.table(data_keg, file = paste(outpath_keg, paste0("info-", ion, ".txt"), sep = "/"), row.names = F, quote = F, sep = "\t")
  
  if(file.exists(paste0(outpath_keg, "/info-neg.txt")) & file.exists(paste0(outpath_keg, "/info-pos.txt"))){
    input1 <- read.table(paste0(outpath_keg, "/info-neg.txt"), sep = "\t", header = TRUE, encoding = 'UTF-8', check.names = F, stringsAsFactors = FALSE, quote = "")
    input2 <- read.table(paste0(outpath_keg, "/info-pos.txt"), sep = "\t", header = TRUE, encoding = 'UTF-8', check.names = F, stringsAsFactors = FALSE, quote = "")
    dat <- rbind(input1, input2)
    dat1 <- dat %>% group_by(description) %>% arrange(desc(mean))
    data_temp <- dat1
    data_temp$description <- tolower(data_temp$description)
    index <- duplicated(data_temp$description)
    dat1$description[index] <- NA
    dat1 <- dat1[order(dat1$description), -2]
    data_out <- dat1[!is.na(dat1$description),]
    write.table(data_out, paste(outpath_keg, "info-diff.txt", sep = "/"), col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
  }
}

# cluster data extract
clu.extract <- function(Group, folder, dat, ion){
  outpath_clu <- paste(folder, paste("Cluster", ion, sep = "-"), sep = "/")
  if(!dir.exists(outpath_clu)) dir.create(outpath_clu, recursive = T)
  
  tab <- str_replace_all(Group, "\\s", "-")
  if (str_detect(tab, "_vs_")){
    sep <- "_vs_"
    tab <-  unlist(strsplit(as.character(tab), "_vs_", perl = TRUE))
  }else{
    sep <- "\\|"
    tab <- unlist(strsplit(as.character(tab), "\\|", perl = TRUE))
  }
  
  data_clu1 <- dat[!is.na(dat$description),]
  data_clu2 <- data_clu1$description
  for(j in 1:length(tab)){
    data_clu2 <- data.frame(data_clu2, data_clu1[, colnames(data_clu1) %in% inputname$name[inputname$group %in% tab[j]]], check.names = F)
  }
  colnames(data_clu2)[1] <- "description"
  write.table(data_clu2, file = paste(outpath_clu, "1.txt", sep = "/"), row.names = F, quote = F, sep = "\t")
}

#10.28新增以description匹配HMDB,C号化合物分类，亚细胞定位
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
}else{
  DATA <- read.csv("pos-dele-iso.csv", sep = ",", check.names = F)
  samplename <- colnames(DATA)[grep("-\\d+$", colnames(DATA))]
  inputname <- data.frame(name = samplename, group = str_remove(samplename, "-\\d+$"))
}

# 差异物筛选step1：输出pos.xlsx，neg.xlsx
Non_tar_step1 <- function(ion){
  file1 <- tolower(paste0(ion, "-dele-iso.csv"))
  file2 <- paste0(getwd(), "/统计分析/", paste0(toupper(paste0("vip-", ion)), ".xlsx"))
  
  print(file1)
  print(file2)
  
  data <-read.csv(file1, sep = ",", header = TRUE, encoding = 'UTF-8', check.names = F, stringsAsFactors = FALSE, na.string = c(0))
  data[data == 0] <- NA
  
  data <- subset(data,data$name != "")
  
  #补全hits.forward_zhumetlib信息*******************************************************************************
  hits.forward_zhumetlib <- data$hits.forward_zhumetlib 
  hits.forward_metlinlib <- data$hits.forward_metlinlib
  hits.forward_zhumetlib[hits.forward_zhumetlib == ""] <- hits.forward_metlinlib[hits.forward_zhumetlib == ""] #以metlinlib补全zhumetlib
  hits.forward_zhumetlib2 <- str_replace_all(hits.forward_zhumetlib, ";.*", "")  #保留；前第一个信息
  
  temp1 <- c("", "", "", "")
  temp1 <- as.data.frame(t(temp1))  #建立空的数据框temp1
  
  hits.forward <- data.frame()
  for (i in 1:length(hits.forward_zhumetlib2)){
    if (hits.forward_zhumetlib2[i] != ""){
      #if (!is.na(hits.forward_zhumetlib2[i])){
      tmp <- unlist(str_match_all(hits.forward_zhumetlib2[i], "\\{.*?\\}"))
      tmp <- str_replace_all(tmp, "[\\{\\}]", "")
      hits.forward <- rbind(hits.forward, as.data.frame(t(tmp)))
    }
    else{
      hits.forward <- rbind(hits.forward, temp1)
    }
  }
  colnames(hits.forward) <- c("score", "adduct", "description", "labid")
  
  alldata_QC <- data[, colnames(data) %in% inputname$name]
  alldata_QC <- as.data.frame(lapply(alldata_QC, as.numeric), check.names = FALSE)
  expr <- alldata_QC[, -c(grep("QC-\\d+$", colnames(alldata_QC), fixed=FALSE))] 
  QC <- alldata_QC[, c(grep("QC-\\d+$", colnames(alldata_QC), fixed=FALSE))]
  First3data <- data.frame(data$name, data$mzmed, data$rtmed)
  colnames(First3data) <- c("name", "m/z", "rt(s)")
  tmprawdata <- cbind(First3data, hits.forward[,1:3], alldata_QC)
  tmprawdata[tmprawdata == ""] <- NA
  wb <- createWorkbook()
  for (i in (1:length(groupvs))){
    print(paste0(i, ".", groupvs[i]))
    
    tab <- str_replace_all(groupvs[i], "\\s", "-")
    if (str_detect(tab, "_vs_")){
      sep <- "_vs_"
      tab <-  unlist(strsplit(as.character(tab), "_vs_", perl = TRUE))
    }else{
      sep <- "\\|"
      tab <- unlist(strsplit(as.character(tab), "\\|", perl = TRUE))
    }
    
    # MEAN
    MEANdata <- c(1:nrow(tmprawdata))
    for(j in 1:length(tab)){
      MEANdata <- data.frame(MEANdata, tmprawdata[, colnames(tmprawdata) %in% inputname$name[inputname$group %in% tab[j]]], check.names = F)
    }
    MEANdata1 <-subset(MEANdata, select = -MEANdata)
    MEAN <- rowMeans(MEANdata1, na.rm = TRUE)
    
    pvalue <- c()
    Foldchange <- c()
    
    if(length(tab) == 2){
      for (m in 1:nrow(tmprawdata)){
        A1 <- as.numeric(tmprawdata[m, colnames(tmprawdata) %in% inputname$name[inputname$group %in% tab[1]]])
        A2 <- as.numeric(tmprawdata[m, colnames(tmprawdata) %in% inputname$name[inputname$group %in% tab[2]]])
        if ((sum(is.na(A1)) < length(A1)/2) & (sum(is.na(A2)) < length(A2)/2)){
          pvalue <-c(pvalue, t.test(A1, A2, alternative = "two.sided", var.equal = TRUE)$p.value)
          Foldchange <- c(Foldchange, mean(A1, na.rm = TRUE) / mean(A2, na.rm = TRUE))
        }else{
          pvalue <- c(pvalue, NA)
          Foldchange <- c(Foldchange, NA)
        }
      }
      sigsig<- data.frame(Foldchange, pvalue, MEAN)
      data1 <- read.xlsx(xlsxFile = file2, sheet = sheetname[i], colNames = T, check.names = F)
      VIPdata <- data.frame(name = data1[,1], VIP = data1[,4])
      tmprawdata2 <- cbind(sigsig, tmprawdata)
      
      #正负离子单独去冗余前所有信息rawdata
      rawdata <- merge(VIPdata, tmprawdata2, by = "name", all= TRUE)
      rawdata$diff <- as.factor(ifelse(!is.na(rawdata$description) & rawdata$VIP>1 & rawdata$`pvalue`<0.1, "diff", NA))
      
    }else if(length(tab) > 2){
      # 正态检验，统计true(p.value>0.05满足正态分布的个数)
      P.test<-c()
      n <- 0
      for(w in 1:nrow(expr)) {
        testexpr <- expr[w,]
        # testexpr <- as.numeric(testexpr)
        testexpr <- as.matrix(testexpr)
        sol <- shapiro.test(as.numeric(testexpr))
        P.test[w] <-sol$p.value
        if(P.test[w]>0.05){
          n <- n+1
        }else{
          n<- n
        }
      }
      outsummary <- summary(P.test > 0.05)
      outsummary <- t(data.frame(a = names(outsummary),b = as.vector(outsummary)))
      write.table(outsummary, file = paste0("summary-", ion, ".txt"), quote = FALSE, sep = "\t", col.names = F, row.names = F)
      
      # 计算p值
      tmpexpr <- expr
      log_tmprawdata <- log2(tmpexpr) #待补充
      
      post_hoc <- c()
      for (m in 1:nrow(tmprawdata)) {
        num <- 0
        x <- c()
        A <- c()
        
        for (j in 1:length(tab)) {
          sample_data <- log_tmprawdata[,colnames(log_tmprawdata) %in% inputname$name[inputname$group %in% tab[j]]][m,]
          # sample_data <- log_tmprawdata[, grep(paste("^", sample, "-\\d+$",sep=""),colnames(log_tmprawdata),perl=TRUE)][k,]
          gp <- pan(as.numeric(sample_data))
          if(length(gp) >= 2){
            num = num + 1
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
          for(n in 1:nrow(post$A)){
            if(post$A[n, 4] < 0.05){
              result <- paste(result, row.names(post$A)[n], sep = ";")
            }
          }
        }else{
          pvalue[m] <- 1
        }
        
        if(result == "" | pvalue[m] > 0.05){
          post_hoc[m] <- "/"
        }else{
          post_hoc[m] <- substring(result, 2)
        }
      }
      # 读取外部twoway p-value
      if(file.exists("twoway.txt")){
        twoway <- read.table("twoway.txt", header = FALSE, sep = "\t", quote = "")[,1]
        if(groupvs[i] %in% twoway){
          out_p_file <- paste0(gsub("\\|", "_", groupvs[i]), "/twoway-", ion, ".txt")
          out_p_data <- read.table(out_p_file, header = T, sep = "\t", quote = "", check.names = F)
          out_p <- out_p_data[, grep("Two-way ANOVA p value Interaction", colnames(out_p_data))]
          pvalue <- out_p
        }
      }
      sigsig<- data.frame(pvalue, MEAN, post_hoc)
      
      rawdata <- cbind(tmprawdata, sigsig)
      rawdata$diff <- as.factor(ifelse(!is.na(rawdata$description) & rawdata$pvalue < 0.05, "diff", NA))
    }
    
    # undiff description/adduct
    rawdata$udif_adduct <- rawdata$adduct
    rawdata$udif_description <- rawdata$description
    
    # diff去重复
    rawdata$description <- ifelse(rawdata$diff != "", rawdata$description, NA)
    rawdata$adduct <- ifelse(rawdata$diff != "", rawdata$adduct, NA)
    rawdata2 <- rawdata %>% group_by(description) %>% arrange(desc(score), desc(MEAN))
    rawdata2_temp <- rawdata2
    rawdata2_temp$description <- tolower(rawdata2_temp$description)
    index <- duplicated(rawdata2_temp$description)
    rawdata2$description[index] <- NA
    rawdata2$adduct[index] <- NA
    
    # undiff去重复
    temp_udif <- rawdata2_temp2 <- rawdata2[is.na(rawdata2$description),] # 对非diff_description部分去重复
    rawdata2_temp3 <- rawdata2[!is.na(rawdata2$description),] # 备份diff_description部分
    rawdata2_temp2$udif_description <- tolower(rawdata2_temp2$udif_description)
    udif_index <- duplicated(rawdata2_temp2$udif_description)
    for(m in 1:length(udif_index)){
      if(rawdata2_temp2$udif_description[m] %in% tolower(rawdata2_temp3$description)){
        udif_index[m] <- TRUE
      }
    }
    temp_udif$udif_description[udif_index] <- NA
    temp_udif$udif_adduct[udif_index] <- NA
    temp_udif2 <- rbind(rawdata2_temp3, temp_udif)
    rawdata2 <- rawdata2[order(rawdata2$name),];temp_udif2 <- temp_udif2[order(temp_udif2$name),]
    rawdata2$udif_adduct <- temp_udif2$udif_adduct
    rawdata2$udif_description <- temp_udif2$udif_description
    rawdata2[rawdata2 == ""] <- NA
    
    rawdata2 <- rawdata2[order(rawdata2$description),]
    
    sty <- createStyle(fontName = "Arial", fontSize = 10)
    
    addWorksheet(wb, sheet = sheetname[i], gridLines = TRUE)
    addStyle(wb,sheet = sheetname[i], sty, cols = 1:(ncol(rawdata2)+1), rows = 1:(nrow(rawdata2)+1), gridExpand = TRUE)
    writeData(wb,sheet = sheetname[i], rawdata2, colNames = TRUE, rowNames = FALSE)
    setColWidths(wb, sheet = sheetname[i], cols = 1:ncol(rawdata2), widths = "auto")
  }
  saveWorkbook(wb, paste(ion, ".xlsx", sep = ""), overwrite = TRUE)
}

Non_tar_step2 <- function(condition = FALSE){
  if(condition){
    wb1 <- createWorkbook()
    wb2 <- createWorkbook()
    wb3 <- createWorkbook()
    wb4 <- createWorkbook()
    for(i in 1:length(groupvs)){
      print(paste0(i, ".", groupvs[i]))
      
      data_neg <- read.xlsx(xlsxFile = "neg.xlsx", sheet = i, colNames = T,check.names = F)
      data_pos <- read.xlsx(xlsxFile = "pos.xlsx", sheet = i, colNames = T,check.names = F)
      if(grepl("_vs_", groupvs[i])){
        folder <- paste(getwd(), groupvs[i], sep = "/")
        dir.create(folder)
        
        data_neg$polarity <- c(rep("neg", nrow(data_neg)))
        data_pos$polarity <- c(rep("pos", nrow(data_pos)))
        data <- rbind(data_neg,data_pos)
        data$updown[!is.na(data$Foldchange)] <- unlist(lapply(data$Foldchange[!is.na(data$Foldchange)], myupdown))
        
        # diff
        data1 <- data[!is.na(data$description) & data$updown == "up",]
        data2 <- data[!is.na(data$description) & data$updown == "down",]
        data <- data[order(data$description),]
        tmp1 <- intersect(data1$description, data2$description)
        data3 <- filter(data,data$description %in% tmp1) # 交集
        data4 <- data3 %>% group_by(description) %>% arrange(desc(score), desc(MEAN))
        data4_temp <- data4
        data4_temp$description <- tolower(data4_temp$description)
        index <- duplicated(data4_temp$description)
        data4$description[index] <- NA
        data4$adduct[index] <- NA
        data4 <- as.data.frame(data4)
        
        data_major <- data[!data$description %in% tmp1,]
        
        all <- rbind(data_major, data4)
        all$sig <-  as.factor(ifelse(!is.na(all$description) & all$pvalue < 0.1, ifelse(all$pvalue < 0.05,'highsig','sig'), NA))
        all_final <- select(all, name, adduct, description, VIP, `Fold change` = `Foldchange`, `p-value` = pvalue, `m/z`, `rt(s)`, everything())# %>% select(-c(score, updown))
		
        final_data_pos <- all_final[all_final$polarity == "pos",]
        final_data_pos <- final_data_pos[order(final_data_pos$sig, final_data_pos$`p-value`),]
        
        final_data_neg <- all_final[all_final$polarity == "neg",]
        final_data_neg <- final_data_neg[order(final_data_neg$sig, final_data_neg$`p-value`),]
        
        # undiff
        Udif <- all
        Udif1 <- Udif[!is.na(Udif$udif_description) & Udif$updown == "up",]
        Udif2 <- Udif[!is.na(Udif$udif_description) & Udif$updown == "down",]
        
        tmp2 <- intersect(Udif1$udif_description, Udif2$udif_description)
        Udif3 <- filter(Udif, Udif$udif_description %in% tmp2)
        Udif4 <- Udif3 %>% group_by(udif_description) %>% arrange(desc(diff),desc(score), desc(MEAN))
        Udif4_temp <- Udif4
        Udif4_temp$udif_description <- tolower(Udif4_temp$udif_description)
        index2 <- duplicated(Udif4_temp$udif_description)
        Udif4$udif_description[index2] <- NA
        Udif4$udif_adduct[index2] <- NA
        Udif4 <- as.data.frame(Udif4)
        
        Udif_major <- Udif[!Udif$udif_description %in% tmp2,]
        Udif_all <- rbind(Udif_major, Udif4) %>% select(-c(score, adduct, description, MEAN, diff, updown)) %>% select(name, adduct = udif_adduct, description = udif_description, VIP, `Fold change` = `Foldchange`, `p-value` = pvalue, `m/z`, `rt(s)`, everything())
        
        final_data_pos_udif <- Udif_all[Udif_all$polarity == "pos",]
        final_data_pos_udif <- final_data_pos_udif[order(final_data_pos_udif$sig, final_data_pos_udif$description),] %>% select(-c(polarity, sig))
        
        final_data_neg_udif <- Udif_all[Udif_all$polarity == "neg",]
        final_data_neg_udif <- final_data_neg_udif[order(final_data_neg_udif$sig, final_data_neg_udif$description),] %>% select(-c(polarity, sig))
        
        # volcano data extract
        outpath_vol_pos <- paste0(folder, "/Volcano-pos"); outpath_vol_neg <- paste0(folder, "/Volcano-neg")
        dir.create(outpath_vol_pos); dir.create(outpath_vol_neg)
        
        data_vol_pos <- data.frame(FC = final_data_pos$`Fold change`, Pvalue = final_data_pos$`p-value`)
        data_vol_pos <- data_vol_pos[!is.na(data_vol_pos$FC),]
        
        data_vol_neg <- data.frame(FC = final_data_neg$`Fold change`, Pvalue = final_data_neg$`p-value`)
        data_vol_neg <- data_vol_neg[!is.na(data_vol_neg$FC),]
        
        write.csv(data_vol_pos, file = paste(outpath_vol_pos, "diff.csv", sep = "/"), row.names = F)
        write.csv(data_vol_neg, file = paste(outpath_vol_neg, "diff.csv", sep = "/"), row.names = F)
        write.table(groupvs[i], file = paste(outpath_vol_pos, "groupname.txt", sep = "/"), row.names = F, col.names = F, quote = F, sep = "\t")
        write.table(groupvs[i], file = paste(outpath_vol_neg, "groupname.txt", sep = "/"), row.names = F, col.names = F, quote = F, sep = "\t")
        
        # KEGG data extract
        keg.extract(data = final_data_pos, folder = folder, "pos")
        keg.extract(data = final_data_neg, folder = folder, "neg")
        
        # cluster data extract
        clu.extract(Group = groupvs[i], folder = folder, dat = final_data_pos, ion = "pos")
        clu.extract(Group = groupvs[i], folder = folder, dat = final_data_neg, ion = "neg")
        
        final_data_pos <- select(final_data_pos, -c(MEAN, score, diff, updown, polarity, sig, udif_adduct, udif_description))
        final_data_neg <- select(final_data_neg, -c(MEAN, score, diff, updown, polarity, sig, udif_adduct, udif_description))
        
        
        len1 <- nrow(final_data_pos[!is.na(final_data_pos$description) & final_data_pos$`p-value`< 0.05,])
        len2 <- nrow(final_data_pos[!is.na(final_data_pos$description) & final_data_pos$`p-value` >= 0.05 & final_data_pos$`p-value`<0.1,])
        len3 <- nrow(final_data_neg[!is.na(final_data_neg$description) & final_data_neg$`p-value`<0.05,])
        len4 <- nrow(final_data_neg[!is.na(final_data_neg$description) & final_data_neg$`p-value` >= 0.05 & final_data_neg$`p-value`<0.1,])
        
      }else{
        folder <- paste(getwd(), gsub("\\|", "_", groupvs[i], perl = "T"), sep = "/")
        dir.create(folder)
        data_neg <- select(data_neg, name, adduct, description, `ANOVA p value` = pvalue, `m/z`, `rt(s)`, everything())
        data_pos <- select(data_pos, name, adduct, description, `ANOVA p value` = pvalue, `m/z`, `rt(s)`, everything())
        
        data_neg$sig <-  as.factor(ifelse(!is.na(data_neg$description) & data_neg$`ANOVA p value` < 0.05, 'sig', NA))
        data_pos$sig <-  as.factor(ifelse(!is.na(data_pos$description) & data_pos$`ANOVA p value` < 0.05, 'sig', NA))
        
        final_data_neg <- data_neg[order(data_neg$sig, data_neg$`ANOVA p value`),]
        final_data_pos <- data_pos[order(data_pos$sig, data_pos$`ANOVA p value`),]
        
        # 为了输出Metabolites合并pos、neg
        all_final <- rbind(data_pos, data_neg)
        all_final <- all_final %>% group_by(description) %>% arrange(desc(score), desc(MEAN))
        index <- duplicated(tolower(all_final$description))
        all_final$description[index] <- NA
        all_final$adduct[index] <- NA
        
        # undiff
        final_data_pos_udif <- data_pos[order(data_pos$sig, data_pos$udif_description, data_pos$`ANOVA p value`),]
        final_data_pos_udif$adduct <- final_data_pos_udif$udif_adduct
        final_data_pos_udif$description <- final_data_pos_udif$udif_description
        
        final_data_neg_udif <- data_neg[order(data_neg$sig, data_neg$udif_description, data_neg$`ANOVA p value`),]
        final_data_neg_udif$adduct <- final_data_neg_udif$udif_adduct
        final_data_neg_udif$description <- final_data_neg_udif$udif_description
        
        final_data_pos <- final_data_pos %>% select(-c(score, diff, udif_adduct, udif_description, sig))
        final_data_neg <- final_data_neg %>% select(-c(score, diff, udif_adduct, udif_description, sig))

        final_data_pos_udif <- final_data_pos_udif %>% select(-c(score, MEAN, diff, udif_adduct, udif_description, sig))
        final_data_neg_udif <- final_data_neg_udif %>% select(-c(score, MEAN, diff, udif_adduct, udif_description, sig))
        
        # kegg data extract
        keg.extract(folder = folder, data = final_data_pos, ion = "pos", ttest = FALSE)
        keg.extract(folder = folder, data = final_data_neg, ion = "neg", ttest = FALSE)
        
        # cluster data extract
        clu.extract(Group = groupvs[i], folder = folder, dat = final_data_pos, ion = "pos")
        clu.extract(Group = groupvs[i], folder = folder, dat = final_data_neg, ion = "neg")
        
        final_data_pos <- final_data_pos %>% select(-MEAN)
        final_data_neg <- final_data_neg %>% select(-MEAN)
        
        len1 <- nrow(final_data_pos[!is.na(final_data_pos$description) & final_data_pos$`ANOVA p value`<0.05,])
        len2 <- 0
        len3 <- nrow(final_data_neg[!is.na(final_data_neg$description) & final_data_neg$`ANOVA p value`<0.05,])
        len4 <- 0
      }

       # Metabolites.txt
       check_File <- all_final %>% group_by(description) %>% arrange(desc(score), desc(MEAN))
       index <- duplicated(tolower(check_File$description))
       check_File$description[index] <- NA
       check_File$adduct[index] <- NA
       check_File <- check_File[order(check_File$description),]

       tab <- unlist(strsplit(groupvs[i], "_vs_|\\|", perl = TRUE))
       Metabolites <- data.frame(description = check_File$description)
       for(j in 1:length(tab)){
         Metabolites <- data.frame(Metabolites, check_File[, colnames(check_File) %in% inputname$name[inputname$group %in% tab[j]]], check.names = F)
       }
       Metabolites <- Metabolites %>% filter(description != "")

       ## Metabolites_16s.txt
       check_File_16s <- all_final[as.vector(all_final[,grep("p-?\\s?value", colnames(all_final))] < 0.05),]
       check_File_16s <- check_File_16s %>% group_by(description) %>% arrange(desc(score), desc(MEAN))
       index_16s <- duplicated(tolower(check_File_16s$description))
       check_File_16s$description[index_16s] <- NA
       check_File_16s$adduct[index_16s] <- NA
       check_File_16s <- check_File_16s[order(check_File_16s$description),]
      
       Metabolites_16s <- data.frame(description = check_File_16s$description)
       for(j in 1:length(tab)){
         Metabolites_16s <- data.frame(Metabolites_16s, check_File_16s[, colnames(check_File_16s) %in% inputname$name[inputname$group %in% tab[j]]], check.names = F)
       }
       Metabolites_16s <- Metabolites_16s %>% filter(description != "")
       write.table(Metabolites, paste0(folder, "/Metabolites.txt"), sep = "\t", quote = F, row.names = F)
       write.table(Metabolites_16s, paste0(folder, "/Metabolites_16s.txt"), sep = "\t", quote = F, row.names = F)
       write.table(check_File, paste0(folder, "/checkFile.txt"), sep = "\t", quote = F, row.names = F, na = "")
       write.table(check_File_16s, paste0(folder, "/checkFile_for_16s.txt"), sep = "\t", quote = F, row.names = F, na = "")
       write.table(all_final, paste0(folder, "/checkFile_all.txt"), sep = "\t", quote = F, row.names = F, na = "")
  
      # diff
      final_data_neg$lowername <-  tolower(final_data_neg$description)
      final_data_pos$lowername <-  tolower(final_data_pos$description)
      final_data_neg <- left_join(final_data_neg, database, by = "lowername")
      final_data_neg <- final_data_neg[,-(ncol(final_data_neg)-7)]
      final_data_pos <- left_join(final_data_pos,database, by = "lowername")
      final_data_pos <- final_data_pos[,-(ncol(final_data_pos)-7)]
      
      # undiff
      final_data_neg_udif$lowername <- tolower(final_data_neg_udif$description)
      final_data_pos_udif$lowername <- tolower(final_data_pos_udif$description)
      final_data_neg_udif <- left_join(final_data_neg_udif, database, by = "lowername")
      final_data_neg_udif <- final_data_neg_udif[,-(ncol(final_data_neg_udif)-7)]
      final_data_pos_udif <- left_join(final_data_pos_udif,database, by = "lowername")
      final_data_pos_udif <- final_data_pos_udif[,-(ncol(final_data_pos_udif)-7)]
      
      # diff wb1:final_data_pos
      addWorksheet(wb1, sheet = sheetname[i], gridLines = TRUE)
      addStyle(wb1, sheet = sheetname[i], sty, cols = 1:(ncol(final_data_pos)+1), rows = 1:(nrow(final_data_pos)+1), gridExpand = TRUE)
      addStyle(wb1, sheet = sheetname[i], stytitle, cols = 1:ncol(final_data_pos), rows = 1, gridExpand = TRUE)
      if(len1!=0 & len2==0){
        addStyle(wb1, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len1+1), gridExpand = TRUE,stack=TRUE)
      }
      if(len1==0&len2!=0){
        addStyle(wb1, sheet=sheetname[i], sty_color2, cols = 2:3,rows = 2:(len2+1), gridExpand = TRUE,stack = TRUE)
      }
      if(len1!=0&len2!=0){
        addStyle(wb1, sheet = sheetname[i], sty_color1, cols = 2:3,rows = 2:(len1+1), gridExpand = TRUE,stack = TRUE)
        addStyle(wb1, sheet = sheetname[i], sty_color2, cols = 2:3,rows = (len1+2):(len2+len1+1), gridExpand = TRUE,stack=TRUE)
      }
      writeData(wb1, sheet = sheetname[i], final_data_pos, colNames = TRUE, rowNames = FALSE)
      setColWidths(wb1, sheet = sheetname[i], cols = 1:ncol(final_data_pos), widths = "auto")
      #==================================================================================================
      
      # diff wb2 final_data_neg
      addWorksheet(wb2, sheet = sheetname[i], gridLines = TRUE)
      addStyle(wb2, sheet = sheetname[i], sty, cols = 1:(ncol(final_data_neg)+1), rows = 1:(nrow(final_data_neg)+1), gridExpand = TRUE)
      addStyle(wb2, sheet = sheetname[i], stytitle, cols = 1:ncol(final_data_neg), rows = 1, gridExpand = TRUE)
      if(len3!=0 & len4==0){
        addStyle(wb2, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len3+1), gridExpand = TRUE, stack=TRUE)
      }
      if(len3==0 & len4!=0){
        addStyle(wb2, sheet=sheetname[i], sty_color2, cols = 2:3,rows = 2:(len4+1), gridExpand = TRUE, stack=TRUE)
      }
      if(len3!=0 & len4!=0){
        addStyle(wb2, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len3+1), gridExpand = TRUE,stack=TRUE)
        addStyle(wb2, sheet=sheetname[i], sty_color2, cols = 2:3,rows = (len3+2):(len4+len3+1), gridExpand = TRUE, stack = TRUE)
      }
      writeData(wb2, sheet = sheetname[i], final_data_neg, colNames=TRUE, rowNames=FALSE)
      setColWidths(wb2, sheet = sheetname[i], cols= 1:ncol(final_data_neg), widths = "auto")
      #===============================================================================================
      
      # # undiff wb3 final_data_pos_udif
      addWorksheet(wb3, sheet = sheetname[i], gridLines = TRUE)
      addStyle(wb3, sheet = sheetname[i], sty, cols = 1:(ncol(final_data_pos_udif)+1), rows = 1:(nrow(final_data_pos_udif)+1), gridExpand = TRUE)
      addStyle(wb3, sheet = sheetname[i], stytitle, cols = 1:ncol(final_data_pos_udif), rows = 1, gridExpand = TRUE)
      if(len1!=0 & len2==0){
        addStyle(wb3, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len1+1), gridExpand = TRUE,stack=TRUE)
      }
      if(len1==0&len2!=0){
        addStyle(wb3, sheet=sheetname[i], sty_color2, cols = 2:3,rows = 2:(len2+1), gridExpand = TRUE,stack = TRUE)
      }
      if(len1!=0&len2!=0){
        addStyle(wb3, sheet = sheetname[i], sty_color1, cols = 2:3,rows = 2:(len1+1), gridExpand = TRUE,stack = TRUE)
        addStyle(wb3, sheet = sheetname[i], sty_color2, cols = 2:3,rows = (len1+2):(len2+len1+1), gridExpand = TRUE,stack=TRUE)
      }
      writeData(wb3, sheet = sheetname[i], final_data_pos_udif, colNames = TRUE, rowNames = FALSE)
      setColWidths(wb3, sheet = sheetname[i], cols = 1:ncol(final_data_pos_udif), widths = "auto")
      # #================================================================================================
      #
      # # undiff wb4 final_data_neg_udif
      addWorksheet(wb4, sheet = sheetname[i], gridLines = TRUE)
      addStyle(wb4, sheet = sheetname[i], sty, cols = 1:(ncol(final_data_neg_udif)+1), rows = 1:(nrow(final_data_neg_udif)+1), gridExpand = TRUE)
      addStyle(wb4, sheet = sheetname[i], stytitle, cols = 1:ncol(final_data_neg_udif), rows = 1, gridExpand = TRUE)
      if(len3!=0 & len4==0){
        addStyle(wb4, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len3+1), gridExpand = TRUE,stack=TRUE)
      }
      if(len3==0&len4!=0){
        addStyle(wb4, sheet=sheetname[i], sty_color2, cols = 2:3,rows = 2:(len4+1), gridExpand = TRUE,stack = TRUE)
      }
      if(len3!=0&len4!=0){
        addStyle(wb4, sheet = sheetname[i], sty_color1, cols = 2:3,rows = 2:(len3+1), gridExpand = TRUE,stack = TRUE)
        addStyle(wb4, sheet = sheetname[i], sty_color2, cols = 2:3,rows = (len3+2):(len4+len3+1), gridExpand = TRUE,stack=TRUE)
      }
      writeData(wb4, sheet = sheetname[i], final_data_neg_udif, colNames = TRUE, rowNames = FALSE)
      setColWidths(wb4, sheet = sheetname[i], cols = 1:ncol(final_data_neg_udif), widths = "auto")
      
    }
    saveWorkbook(wb1, "附件1_1样本POS.xlsx", overwrite = TRUE)
    saveWorkbook(wb2, "附件1_2样本NEG.xlsx", overwrite = TRUE)
    saveWorkbook(wb3, "附件1_1样本POS_定性.xlsx", overwrite = TRUE)
    saveWorkbook(wb4, "附件1_2样本NEG_定性.xlsx", overwrite = TRUE)
  }
}

print("start pos Non_tar_step1")
Non_tar_step1("pos")
print("start neg Non_tar_step1")
Non_tar_step1("neg")
print("start Non_tar_step2")
Non_tar_step2(condition = file.exists("pos.xlsx") & file.exists("neg.xlsx"))
