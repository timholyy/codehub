Arg <- commandArgs(T)
path <- as.character(Arg[1])
setwd(path)
project <- as.character(tolower(Arg[2]))
# project <- "d"

# path <- "C:\\Users\\qtong\\Desktop\\GC-MS开发\\测试\\短链脂肪酸\\P20190701162\\"


file <- "附件1.xlsx"
groupfile <- "groupvs.txt"

if(project == "zc")
  FileName <- "附件1_中长链脂肪酸结果列表.xlsx" else FileName <- "附件1_短链脂肪酸结果列表.xlsx"

# rm(list = ls())
library(openxlsx)
library(dplyr)
library(ggplot2)
library(reshape2)
library(stringr)
library(RColorBrewer)
library(plotrix)
library(genefilter)
library(ComplexHeatmap)
library(circlize)
library(ggpubr)
library(ggsci)
library(RMySQL)
options(stringsAsFactors = F)
options(warn = -1)
windowsFonts(RMN=windowsFont("Times New Roman"))

Pallet <- pal_jco("default")(10)
cbPalette <- c("#999999", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
sty <- createStyle(fontName = "Arial", fontSize = 10)
stytitle <- createStyle(fontName = "Arial", fontSize = 10, textDecoration = "bold", halign = "left", fgFill = "#CCCCCC")
sty_color <- createStyle(fgFill = "yellow")

# 中长链脂肪酸barplot函数
if(project == "zc"){
  gap.barplot <- function(df, gap = TRUE, y.cols = 1:ncol(df), sd.cols = NULL, btm = NULL, top = NULL, min.range = 10,
                          max.fold = 5, ratio = 1, gap.width = 1, brk.type = "normal", brk.bg = "white", brk.srt = 135,
                          brk.size = 1, brk.col = "black", brk.lwd = 1, cex.error = 1, ylab = "Concentration(ug/g)",
                          upblank.ratio = 1.1, note.hight.ratio = 1.1,...) {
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
          sdd <- y - sdx  # 不太需要（TQ）
          ylim <- c(0, max(sdu) * 1.3) # upblank.ratio
          
          if(gap){
            ## 如果没有设置btm或top，自动计算
          if (is.null(btm) | is.null(top)) {
            autox <- .auto.breaks(dt = sdu, min.range = min.range, max.fold = max.fold) #dt= sdu
            if (autox$flag) {
              btm <- autox$btm
              top <- autox$top
            } else {
              xx <- barplot(y, beside = TRUE, axes = FALSE, ylim = ylim, ylab = ylab, legend.text = colnames(df[,y.cols]),
                            args.legend = list(x = "topright", horiz=FALSE, cex=1, bty="n")
                            , ...)
              if (!missing(sd.cols))
                errorbar(xx, y, sdu - y, horiz = FALSE, cex = cex.error)
              axis(2, labels = TRUE, las = 2)
              axis(1, at = (xx[1,] + xx[length(y.cols),])/2, labels = rownames(df), las=1, tick = FALSE)
              text(x=(xx[1,] + xx[length(y.cols),])/2, y = max(sdu)*note.hight.ratio, labels = df$Note)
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
            xx <- barplot(y, beside = TRUE, ylim = v_ylim*upblank.ratio, axes = FALSE, names.arg = rep("", nrow(df)),
                          ylab = ylab, legend.text = colnames(df[,y.cols]),
                          args.legend = list(x = "topright", horiz=FALSE, cex=1, bty="n")
                          , ...)
            ## Real ticks and labels
            brks1 <- pretty(seq(0, btm, length = 10), n = 4)
            brks1 <- brks1[brks1 >= 0 & brks1 < btm]
            brks2 <- pretty(seq(top, r_tps2, length = 10), n = 4)
            brks2 <- brks2[brks2 > top & brks2 <= r_tps2]
            labx <- c(brks1, brks2)
            ## Virtual ticks
            brks <- c(brks1, brks2 * lmx[2] + lmx[1])
            axis(2, at = brks, labels = labx, las = 2)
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
          }else{
            xx <- barplot(y, beside = TRUE, ylim = ylim, axes = FALSE, names.arg = rep("", nrow(df)),
                          ylab = paste0("Concentration(", Unit, ")" ),legend.text = colnames(df[,y.cols]),
                          args.legend = list(x = "topright",horiz=FALSE,cex=1,bty="n"),
                          ...)
            axis(2, labels = TRUE, las = 2)
            box()
          }
          ## error bars
          if (!missing(sd.cols))
            errorbar(xx, y, sdu - y, horiz = FALSE, cex = cex.error)
          text(x=(xx[1,] + xx[length(y.cols),])/2, y = max(sdu)*note.hight.ratio, labels = df$Note)
          axis(1, at = (xx[1,] + xx[length(y.cols),])/2, labels = rownames(df), las=2, tick = FALSE)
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
      # arrows(x, y, y1 = y - sd.lwr, length = 0.1 * cex, angle = 90, ...)
      arrows(x, y, y1 = y + sd.upr, length = 0.1 * cex, angle = 90, ...)
    } else {
      # arrows(y, x, x1 = y, length = 0.1 * cex, angle = 90, ...)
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
}
#判断是否有两组至少两个通道有值
pan<-function(x){
  num<-length(x)-sum(is.na(x))
  if(num>=2){
    return(na.omit(x))
  }else{
    return(na.omit(x))
  }
}
data <- read.xlsx(file, sheet = "含量整合", check.names = F)

ReportPath <- "报告及附件/"
dir.create(ReportPath)
#QC_RSD.png
if(any(str_detect(colnames(data), "QC-\\d+$"))){
  QC <- data[, grep(paste0("^", "QC", "-\\d+$"), colnames(data))]
  rownames(QC) <- data[,1]
  #计算RSD(RSD=STDEV/Average,stdev=sd,average=mean)
  RSD <- function(x){
    m <- mean(x, na.rm=T)
    s <- sd(x, na.rm=T)                    
    RSD <- s/m
    return(RSD = RSD)
  }
  QC_RSD <- as.matrix(apply(QC, 1, RSD))
  QC_RSD1 <- as.matrix(QC_RSD[!is.na(QC_RSD),]) * 100
  png(filename = paste0(ReportPath, "QC_RSD.png"), width = 20, height = 18, units ="cm", res = 300)
  par(mar=c(15, 4, 5, 4)+0.1, family="RMN", font.lab=2, font.axis=1, cex.lab=1, cex.axis=1)
  RSDmax <- max(QC_RSD, na.rm=TRUE)
  ymax <- 0
  if (RSDmax > 50){
    ymax <-  50
  }else if (RSDmax < 20){
    ymax <-  25
  }else{
    ymax <-  RSDmax 
  }
  bar <- barplot(QC_RSD1, space=c(0,1), ylim=c(0, ymax * 2), ylab = "QC RSD Percentage(%)", beside=TRUE, horiz=FALSE, col="#87CEEB", col.axis="black", col.lab="black")
  mtext(rownames(QC_RSD1), side=1, line=1, at=bar, col="black", cex=0.8, las=2)
  abline(h=30, col="red", lwd=1.5, lty=2)
  dev.off()
}
#--------------------------------------------------------------------------------------------------------------------------
#===newname.xlsx===
# regroup or not
if(file.exists("newname.xlsx")){
  newname <- read.xlsx("newname.xlsx", rowNames = F, check.names = F)
  Name <- melt(newname, id = colnames(newname)[1])
  inputname <- select(Name, colnames(Name)[1], value) %>% filter(value != "")
  names(inputname) <- c("name", "group")
  inputname <- rbind(filter(inputname, group != "QC"), filter(inputname, group == "QC"))
}else{
  DATA <- data
  samplename <- colnames(DATA)[grep("-\\d+$", colnames(DATA))]
  inputname <- data.frame(name = samplename, group = str_remove(samplename, "-\\d+$"))
}

# 计算含量整合表单中均值、各类型sum
Unit <- levels(factor(data$Unit))
data_bq <- read.xlsx(file, sheet = "标曲", check.names = F)
colnames(data_bq)[2:4] <- c("Linear equation", expression(R^2), "Linear range (ug/ml)")

Sample_QC <- data.frame(data[,colnames(data) %in% inputname$name], row.names = data$Abbreviation, check.names = F)
Tabs <- levels(factor(inputname$group))
Mean_sample <- 1:nrow(Sample_QC)
for(i in 1:length(Tabs)){
  Mean_sample <- data.frame(Mean_sample, Sample_QC[,inputname[which(inputname$group == Tabs[i]), 1]] %>% rowMeans(na.rm = T), check.names = F)
}
colnames(Mean_sample)[2:ncol(Mean_sample)] <- paste0("Mean_", Tabs)

if(project == "zc"){
  Sample_QC <- Mean_sample[,2:ncol(Mean_sample)] %>% data.frame("RSD%" = QC_RSD *100, Sample_QC, check.names = F)
  Subsum.fun <- function(Data, reg){
    A <- Data[grep(reg, rownames(Data)),] %>% apply(2, function(x) sum(x, na.rm = T))
  }
  Total_SFA <- Subsum.fun(Sample_QC, reg = ":0$")
  Total_MUFA <- Subsum.fun(Sample_QC, reg = ":1T?N\\d$")
  Total_PUFA <- Subsum.fun(Sample_QC, reg = ":[^01]")
  Total_N3 <- Subsum.fun(Sample_QC, reg = "N3$")
  Total_N6 <- Subsum.fun(Sample_QC, reg = "N6$")
  Sample_QC <- rbind(Sample_QC, Total_SFA=Total_SFA, Total_MUFA=Total_MUFA,
                     Total_PUFA=Total_PUFA, Total_N3=Total_N3, Total_N6=Total_N6)
  Sample_QC$`RSD%`[(nrow(Sample_QC)-4):nrow(Sample_QC)] <- "/"
  data_front <- select(data, Abbreviation, Name, Unit)
  data_front[(nrow(data_front)+1):(nrow(data_front)+5), 1] <- paste0("Total_", c("SFA", "MUFA", "PUFA", "N3", "N6"))
  data_front[(nrow(data_front)-4):(nrow(data_front)), 2] <- "/"
  data_front[(nrow(data_front)-4):(nrow(data_front)), 3] <- Unit
}else{
  Sample_QC <- Mean_sample[,2:ncol(Mean_sample)] %>% data.frame(Sample_QC, check.names = F)
  data_xtsyx <- read.xlsx(file, sheet = "系统适应性", check.names = F)
  colnames(data_xtsyx)[1] <- "Serial number"
  Sum_all <- apply(Sample_QC, 2, function(x) sum(x, na.rm = T))
  Sample_QC <- rbind(Sample_QC, Sum_all=Sum_all)
  data_front <- select(data, Name, Unit)
  data_front[nrow(data_front)+1,] <- c("Total_SCFA", Unit)
}
data <- data.frame(data_front, Sample_QC, check.names = F)
data[data=="NaN"] <- NA

con <- dbConnect(MySQL(),
                 host = '47.103.69.42',
                 username = 'apt',
                 password = 'sibs',
                 dbname = 'GC_title')
dbSendQuery(con,'SET NAMES gbk')
tmp <- c("zc" = "MLCFA", "dl" = "SCFA")
sql <- paste0("select * from ", tmp[project], ";")
data_bt <- dbGetQuery(con, sql)
dbDisconnect(con)  # 断开数据库的连接

wb <- createWorkbook()
# 表头说明sheet
addWorksheet(wb, sheet = "表头说明", gridLines = TRUE)
writeData(wb, sheet = "表头说明", data_bt, colNames = T, rowNames = FALSE)
setColWidths(wb, sheet = "表头说明", cols = 1:ncol(data_bt), widths = "auto")
# 含量整合sheet
addWorksheet(wb, sheet = "含量整合", gridLines = TRUE)
addStyle(wb, sheet = "含量整合", sty, cols = 1:ncol(data)+1, rows = 1:nrow(data)+1, gridExpand = TRUE)
addStyle(wb, sheet = "含量整合", stytitle, cols =1:ncol(data), rows =1, gridExpand = TRUE)
writeData(wb, sheet = "含量整合", data, colNames = T, rowNames = FALSE)
setColWidths(wb, sheet = "含量整合", cols = 1:ncol(data), widths = "auto")
# 标曲sheet
addWorksheet(wb, sheet = "标曲", gridLines = TRUE)
addStyle(wb, sheet = "标曲", sty, cols = 1:ncol(data_bq)+1, rows = 1:nrow(data_bq)+1, gridExpand = TRUE)
addStyle(wb, sheet = "标曲", stytitle, cols =1:ncol(data_bq), rows =1, gridExpand = TRUE)
writeData(wb, sheet = "标曲", data_bq, colNames = T, rowNames = FALSE)
setColWidths(wb, sheet = "标曲", cols = 1:ncol(data_bq), widths = "auto")
# 短链脂肪酸系统适应性sheet
if(project == "dl"){
  addWorksheet(wb, sheet = "系统适应性", gridLines = TRUE)
  addStyle(wb, sheet = "系统适应性", sty, cols = 1:ncol(data_xtsyx)+1, rows = 1:nrow(data_xtsyx)+1, gridExpand = TRUE)
  addStyle(wb, sheet = "系统适应性", stytitle, cols =1:ncol(data_xtsyx), rows =1, gridExpand = TRUE)
  writeData(wb, sheet = "系统适应性", data_xtsyx, colNames = T, rowNames = FALSE)
  setColWidths(wb, sheet = "系统适应性", cols = 1:ncol(data_xtsyx), widths = "auto")
}

group <- read.table("groupvs.txt", header = FALSE, sep = "\t")
groupvs <- as.vector(group[, 1]) %>% str_remove_all(" ")

#判断各比较组长度，字符数>31输出sheetname.txt
sheetnames <- c() # 写入xlsx工作簿sheetname
sheetnames_txt <- c() #提供给客户查看全称
anova <- c()
pair <- c()
folders0 <- c()
for (i in 1:length(groupvs)) {
  folders0 <- c(folders0, gsub("\\|", "_", groupvs[i], perl = TRUE))
  if(grepl("\\|", groupvs[i], perl = T)){
    anova <- c(anova, groupvs[i])
  }else pair <- c(pair, groupvs[i])
  if(all(nchar(groupvs) < 31))
    sheetnames[i] <- groupvs[i]
  else{
    sheetnames[i] <- paste(i, str_sub(groupvs[i], end = (30-nchar(i))), sep = ".") #当不可写入sheet名时，sheetnames[i]会带序号前缀
    sheetnames_txt[i] <- paste0(i, ".", groupvs[i])
    #print(paste0("[", groupvs[i], "]", " is too long to write in sheetname!"))
    write.table(sheetnames_txt, paste0(ReportPath, "Sheetnames.txt"), sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE) # 给客户查看
  }
}
# 是否输出folders1.txt
# if(length(pair) != 0) write.table(pair, "folders1.txt", sep = "\t", quote = F, col.names = F, row.names = F)

# 是否输出folders2.txt
# if(length(anova) != 0){
#   write.table(gsub("\\|", "_", anova, perl = T), "folders2.txt", sep = "\t", quote = F, col.names = F, row.names = F)
# }
# write.table(folders0, "folders.txt", sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

for(i in 1:length(groupvs)){
  print(paste0(i, ".", groupvs[i]))
  folder <- str_replace_all(groupvs[i], "\\|", "_")
  # dir.create(folder)
  
  if (str_detect(groupvs[i], "_vs_")){
    sep <- "_vs_"
    tab <-  unlist(strsplit(as.character(groupvs[i]), "_vs_", perl = TRUE))
  }else{
    sep <- "\\|"
    tab <- unlist(strsplit(as.character(groupvs[i]), "\\|", perl = TRUE))  
  }
  grouplength <- length(tab)
  #-------------data_tab只包括比较组数据-------------------
  #data_tab：该比较组涉及的样品
  data_tab1 <- c(1:nrow(data))
  Replicated <- c()
  for (j in 1:grouplength) {
    Replicated <- c(Replicated, sum(colnames(data) %in% inputname$name[inputname$group %in% tab[j]]))
    data_tab1 <- data.frame(data_tab1, data[, colnames(data) %in% inputname$name[inputname$group %in% tab[j]]],
                            stringsAsFactors = FALSE, check.names = FALSE)
    if(Replicated[j] == 1){
      colnames(data_tab1)[ncol(data_tab1)] <- colnames(data)[which(colnames(data)==inputname$name[inputname$group %in% tab[j]])]
    }
  }
  data_tab <- subset(data_tab1, select = -data_tab1)
  # 待沟通Name/Abbreviation
  rownames(data_tab) <- data[,1]
  #==================================计算p-value & Fold change====================================#
  #==========================================t.test==============================================#
  if(grouplength == 2){
    if(any(Replicated > 2)){
      pvalue <- c()
      Foldchange <- c()
      for(m in 1:nrow(data_tab)){
        A1 <- as.numeric(data[m, colnames(data) %in% inputname$name[inputname$group %in% tab[1]]])
        A2 <- as.numeric(data[m, colnames(data) %in% inputname$name[inputname$group %in% tab[2]]])
        if(sum(is.na(A1)) < ceiling(Replicated[1]/2) && sum(is.na(A2)) < ceiling(Replicated[2]/2)){
          pvalue[m] <- c(t.test(A1, A2, alternative = "two.side", var.equal = TRUE)$p.value)
          Foldchange[m] <- c(mean(A1, na.rm = TRUE)/mean(A2, na.rm = TRUE))
        }else{  #通道值小于该组一半的不计算p-value与Fold change
          pvalue[m] <- NA
          Foldchange[m] <- NA
        }
      }
    }else{
      # 读取外部pvalue
      if(dir.exists(folder)){
        file_sig <- dir(path = folder, pattern = "xlsx")
        if("TRUE" %in% grepl("\\~\\$",file_sig)){
          file_sig <- file_sig[-grep("^\\~\\$", file_sig)] #删去打开excel时产生的临时文件
        }
        file_sig <- paste(folder, file_sig[grep("^significance", file_sig)], sep = "/")
        
        if(file.exists(file_sig)){
          out_data <- read.xlsx(file_sig, rowNames = T, check.names = F)
          if(any(str_detect(colnames(out_data), "Significance."))){
            Index <- match(rownames(data_tab), rownames(out_data))
            out_data <- out_data[Index,]
            out_pvalue <- out_data[, grep("Significance.[AB]$", colnames(out_data))]
          }else print(paste0(groupvs[i], " needs to calculate Significance A/B p-value"))
        }else print(paste(groupvs[i], " needs to extract Significance A/B data"))
      }
      
      Foldchange <- c()
      pvalue <- c()
      for(m in 1:nrow(data_tab)){
        A1 <- as.numeric(data[m, colnames(data) %in% inputname$name[inputname$group %in% tab[1]]])
        A2 <- as.numeric(data[m, colnames(data) %in% inputname$name[inputname$group %in% tab[2]]])
        if(any(!is.na(A1)) && any(!is.na(A2))){
          Foldchange[m] <- c(mean(A1, na.rm = TRUE)/mean(A2, na.rm = TRUE))
          pvalue[m] <- out_pvalue[m]
        }else{  #通道值小于该组一半的不计算p-value与Fold change
          Foldchange[m] <- NA
          pvalue[m] <- NA
        }
      }
    }
    sigsig <- data.frame("Fold change" = Foldchange, "p-value" = pvalue, check.names = FALSE)
    data_tab_final <- data.frame(data_front, sigsig, data_tab, check.names = FALSE)
  }
  
  if(grouplength > 2){
    #==============oneway==================
    log_data_tab <- log2(data_tab)
    pvalue <- c()
    for(m in 1:nrow(log_data_tab)){
      x <- c()
      A <- c()
      num <- 0
      for (k in 1:grouplength){
        sample_data <- log_data_tab[, colnames(log_data_tab) %in% inputname$name[inputname$group %in% tab[k]]][m,]
        gp<-pan(as.numeric(sample_data))
        if(length(gp)>=2){
          num = num+1
          x <- c(x, gp)
          A <- c(A, rep(k, length(gp)))
        }
      }
      
      if(num >= 2){
        A <- factor(A)
        lamp <- data.frame(x, A)
        lamp.avc <- aov(x ~ A, data = lamp)
        a <- summary(lamp.avc)
        pvalue[m] <- a[[1]]$`Pr(>F)`[1]
      }else pvalue[m] <- NA
    }
    
    #=============twoway==================
    # 读取外部twoway p值
    file_twoway <- paste0(folder, "/twoway.xlsx")
    if(dir.exists(folder)){
      if(file.exists(file_twoway)){
        out_data <- read.xlsx(file_twoway, rowNames = T, check.names = F)
        if("Two-way.ANOVA.p.value.Interaction" %in% colnames(out_data)){
          Index <- match(rownames(data_tab), rownames(out_data))
          out_data <- out_data[Index,]
          out_pvalue <- out_data$`Two-way.ANOVA.p.value.Interaction`
          # pvalue[pvalue==1] <- NA
        }else{
          print(paste0(groupvs[i], " needs to calculate twoway anova p-value"))
          cat("该组定量表单中p值为oneway anova结果，需要计算twoway anova pvalue", file = paste0("ERROR_group[", folder, "].txt"))
        }
      }
    }
    
    # 判断是否计算twoway
    if(file.exists(file_twoway) & exists("out_pvalue")){
      for(m in 1:length(pvalue)){
        if(!is.na(pvalue[m])){
          pvalue[m] <- out_pvalue[m]
        }
      }
    }
    data_tab_final <- data.frame(data_front, "p-value" = pvalue, data_tab, check.names = FALSE)
  }
  
  data_tab_final <- rbind(data_tab_final[order(data_tab_final[-grep("^Total_", data_tab_final[,1]),]$`p-value`),],
                          data_tab_final[grep("^Total_", data_tab_final[,1]),])
  length <- sum(na.omit(data_tab_final$`p-value`[-grep("^Total_", data_tab_final[,1])]) < 0.05)
  
  # 删除环境中外部p值相关变量
  rm("out_pvalue", "out_data", "file_sig")
  #=========================================写入附件1 定量分析结果===============================================
  addWorksheet(wb, sheetName = sheetnames[i], gridLines = TRUE)
  addStyle(wb, sheet = sheetnames[i], sty, cols = 1 : ncol(data_tab_final)+1, rows = 1 : nrow(data_tab_final)+1, gridExpand = TRUE)
  addStyle(wb, sheet = sheetnames[i], stytitle, cols =1 : ncol(data_tab_final), rows =1, gridExpand = TRUE)
  if(length != 0) addStyle(wb, sheet = sheetnames[i], sty_color, cols = 1, rows = 2:(length+1), gridExpand = TRUE, stack=TRUE)
  writeData(wb, sheet = sheetnames[i], data_tab_final, colNames = TRUE, rowNames = FALSE)
  setColWidths(wb, sheet = sheetnames[i], cols = 1 : ncol(data_tab_final), widths = "auto")
  
  # 删除全为空的行==>不严谨，筛通道值
  # data_tab1 <- data_tab[!apply(data_tab, 1, function(x) sum(is.na(x)))==sum(Replicated),]
  data_tab1 <- data_tab[!is.na(pvalue),]
  data_tab1$pvalue <- na.omit(pvalue)
  data_tab1$note <- ifelse(data_tab1$pvalue < 0.05, ifelse(data_tab1$pvalue < 0.01, "**", "*"), "")
  SampleData <- as.matrix(data_tab1[,1:(ncol(data_tab1)-2)])
  
  HeatmapPath <- paste0(ReportPath, folder, "/Heatmap/")
  dir.create(HeatmapPath, recursive = T)
  
  # 待沟通
  ClusterData <- SampleData[-grep("^Total_", rownames(SampleData)),]
  
  if(nrow(SampleData) != 2){
    if(ncol(ClusterData) > 2){
      
      for(p in 1:length(ClusterData[,1])){
        ClusterData[p,] <- (ClusterData[p,] - mean(ClusterData[p,],na.rm=TRUE))/sd(ClusterData[p,],na.rm=TRUE)
      }
      
      #新增循环控制图形大小
      row_height <- nrow(ClusterData)
      max_name_width <- max(nchar(row.names(ClusterData)))
      if (max_name_width > 40){
        pic_width <- 1/3*max_name_width + 5           #控制.png与pdf画布大小，当样本名超出画布时，可延长画布宽度
      }else{
        pic_width <- 20
      }
      
      if(ncol(ClusterData) > 40){
        pic_width <- pic_width * 1.5
      }
      
      col_number <- max(abs(ClusterData), na.rm = TRUE)
      if(nrow(ClusterData) > 4){
        #样本不聚类 
        if (row_height < 11){
          png(filename = paste0(HeatmapPath, "Heatmap.png"), family="RMN", width = pic_width, height = 8,units ="cm",res=600)
          pdf(file = paste0(HeatmapPath, "Heatmap.pdf"), family="Times", width = pic_width/2.5, height = 4)
        }else if (row_height < 17){
          png(filename = paste0(HeatmapPath, "Heatmap.png"), family="RMN", width = pic_width, height = 10,units ="cm",res=600)
          pdf(file = paste0(HeatmapPath, "Heatmap.pdf"), family="Times", width = pic_width/2.5, height = 4.5)
        }else if (row_height < 30){
          png(filename = paste0(HeatmapPath, "Heatmap.png"), family="RMN", width = pic_width, height = row_height/2,units ="cm",res=600)
          pdf(file = paste0(HeatmapPath, "Heatmap.pdf"), family="Times", width = pic_width/2.5, height = row_height/5)
        }else if(row_height < 45){
          png(filename = paste0(HeatmapPath, "Heatmap.png"), family="RMN", width = pic_width, height = row_height/2,units ="cm",res=600)
          pdf(file = paste0(HeatmapPath, "Heatmap.pdf"), family="Times", width = pic_width/2.5, height = row_height/5)
        }else{
          png(filename = paste0(HeatmapPath, "Heatmap.png"), family="RMN", width = pic_width, height = row_height/3,units ="cm",res=600)
          pdf(file = paste0(HeatmapPath, "Heatmap.pdf"), family="Times", width = pic_width/2.5, height = row_height/6)
        }
        p <- Heatmap(ClusterData,
                     name = " ",                                                        # 图例名称
                     col = colorRamp2(c(-col_number, 0, col_number), c("blue", "white", "red")),     # 聚类图颜色
                     column_names_side = "top",                                        # 样本聚类名位置
                     #             show_column_names = FALSE,                                       
                     row_dend_side = "left",                                           # 样本聚类树杈位置
                     #             show_row_dend = FALSE,
                     row_names_gp = gpar(fontsize = 8, fontface = "plain"),            # 蛋白id样式(字体及大小)
                     column_names_gp = gpar(fontsize = 10, fontface = "plain"),        # 样本名样式(字体及大小)
                     width = unit(10, "cm"),              #每个单元格宽度，当样本名调整麻烦时，可增大width，也可减小 column_names_gp中fontsize数值                                         
                     heatmap_legend_param = list(color_bar = "continuous",legend_direction="horizontal",  
                                                 title_position = "topcenter",legend_width = unit(5, "cm")),    # 图例样式
                     column_dend_height = unit(2, "cm"),                                                        # 样品树杈高度
                     row_dend_width = unit(3, "cm"),                                                            # 蛋白树杈高度
                     clustering_distance_rows = "euclidean",                           # 蛋白聚类距离
                     #clustering_distance_columns = "euclidean",                       # 样品聚类距离
                     clustering_method_rows = "average",                               # 蛋白聚类方法
                     #clustering_method_columns = "average"                            # 样品聚类方法
                     
                     cluster_columns = FALSE                                           #不对样品聚类
        )
        p <- draw(p,heatmap_legend_side="bottom")                                      # 图例位置
        dev.off()
        # Error in UseMethod("depth") : "depth"没有适用于"NULL"目标对象的方法
        p <- Heatmap(ClusterData,
                     name = " ",                                                        # 图例名称
                     col = colorRamp2(c(-col_number, 0, col_number), c("blue", "white", "red")),     # 聚类图颜色
                     column_names_side = "top",                                        # 样本聚类名位置
                     #             show_column_names = FALSE,                                       
                     row_dend_side = "left",                                           # 样本聚类树杈位置
                     #             show_row_dend = FALSE,
                     row_names_gp = gpar(fontsize = 8, fontface = "plain"),            # 蛋白id样式(字体及大小)
                     column_names_gp = gpar(fontsize = 10, fontface = "plain"),        # 样本名样式(字体及大小)
                     width = unit(10, "cm"),              #每个单元格宽度，当样本名调整麻烦时，可增大width，也可减小 column_names_gp中fontsize数值                                         
                     heatmap_legend_param = list(color_bar = "continuous",legend_direction="horizontal",  
                                                 title_position = "topcenter",legend_width = unit(5, "cm")),    # 图例样式
                     column_dend_height = unit(2, "cm"),                                                        # 样品树杈高度
                     row_dend_width = unit(3, "cm"),                                                            # 蛋白树杈高度
                     clustering_distance_rows = "euclidean",                           # 蛋白聚类距离
                     #clustering_distance_columns = "euclidean",                       # 样品聚类距离
                     clustering_method_rows = "average",                               # 蛋白聚类方法
                     #clustering_method_columns = "average"                            # 样品聚类方法
                     
                     cluster_columns = FALSE                                           #不对样品聚类
        )
        p <- draw(p,heatmap_legend_side="bottom")
        dev.off()
        
        ###样本聚类
        if (row_height < 11){
          png(filename = paste0(HeatmapPath, "Heatmap_sample.png"), family="RMN", width = pic_width, height = 10,units ="cm", res=600)
          pdf(file = paste0(HeatmapPath, "Heatmap_sample.pdf"), family="Times", width = pic_width/2.5, height = 4.5)
        }else if (row_height < 17){
          png(filename = paste0(HeatmapPath, "Heatmap_sample.png"), family="RMN", width = pic_width, height = 12,units ="cm", res=600)
          pdf(file = paste0(HeatmapPath,"Heatmap_sample.pdf"), family="Times", width = pic_width/2.5, height = 5)
        }else if (row_height < 30){
          png(filename = paste0(HeatmapPath, "Heatmap_sample.png"), family="RMN", width = pic_width, height = row_height/1.5,units ="cm", res=600)
          pdf(file = paste0(HeatmapPath, "Heatmap_sample.pdf"), family="Times", width = pic_width/2.5, height = row_height/4)
        }else if(row_height < 45){
          png(filename = paste0(HeatmapPath, "Heatmap_sample.png"), family="RMN", width = pic_width, height = row_height/2,units ="cm",res=600)
          pdf(file = paste0(HeatmapPath, "Heatmap_sample.pdf"), family="Times", width = pic_width/2.5, height = row_height/5)
        }else{
          png(filename = paste0(HeatmapPath, "Heatmap_sample.png"), family="RMN", width = pic_width, height = row_height/3,units ="cm",res=600)
          pdf(file = paste0(HeatmapPath, "Heatmap_sample.pdf"), family="Times", width = pic_width/2.5, height = row_height/6)
        }
        p <- Heatmap(ClusterData,
                     name = " ",                                                        # 图例名称
                     col = colorRamp2(c(-col_number, 0, col_number), c("blue", "white", "red")),     # 聚类图颜色
                     column_names_side = "top",                                        # 样本聚类名位置
                     #             show_column_names = FALSE,                                       
                     row_dend_side = "left",                                           # 样本聚类树杈位置
                     #             show_row_dend = FALSE,
                     row_names_gp = gpar(fontsize = 8, fontface = "plain"),            # 蛋白id样式(字体及大小)
                     column_names_gp = gpar(fontsize = 10, fontface = "plain"),        # 样本名样式(字体及大小)
                     width = unit(10, "cm"),                                            
                     heatmap_legend_param = list(color_bar = "continuous",legend_direction="horizontal",  
                                                 title_position = "topcenter",legend_width = unit(5, "cm")),    # 图例样式
                     column_dend_height = unit(2, "cm"),                                                        # 样品树杈高度
                     row_dend_width = unit(3, "cm"),                                                            # 蛋白树杈高度
                     clustering_distance_rows = "euclidean",                           # 蛋白聚类距离
                     clustering_distance_columns = "euclidean",                       # 样品聚类距离
                     clustering_method_rows = "average",                               # 蛋白聚类方法
                     clustering_method_columns = "average"                            # 样品聚类方法
                     #cluster_columns = FALSE                                           #不对样品聚类
        )
        p <- draw(p, heatmap_legend_side="bottom")                                      # 图例位置
        dev.off()
        
        p <- Heatmap(ClusterData,
                     name = " ",                                                        # 图例名称
                     col = colorRamp2(c(-col_number, 0, col_number), c("blue", "white", "red")),     # 聚类图颜色
                     column_names_side = "top",                                        # 样本聚类名位置
                     #             show_column_names = FALSE,                                       
                     row_dend_side = "left",                                           # 样本聚类树杈位置
                     #             show_row_dend = FALSE,
                     row_names_gp = gpar(fontsize = 8, fontface = "plain"),            # 蛋白id样式(字体及大小)
                     column_names_gp = gpar(fontsize = 10, fontface = "plain"),        # 样本名样式(字体及大小)
                     width = unit(10, "cm"),                                            
                     heatmap_legend_param = list(color_bar = "continuous",legend_direction="horizontal",  
                                                 title_position = "topcenter",legend_width = unit(5, "cm")),    # 图例样式
                     column_dend_height = unit(2, "cm"),                                                        # 样品树杈高度
                     row_dend_width = unit(3, "cm"),                                                            # 蛋白树杈高度
                     clustering_distance_rows = "euclidean",                           # 蛋白聚类距离
                     clustering_distance_columns = "euclidean",                       # 样品聚类距离
                     clustering_method_rows = "average",                               # 蛋白聚类方法
                     clustering_method_columns = "average"                            # 样品聚类方法
                     #cluster_columns = FALSE                                           #不对样品聚类
        )
        p <- draw(p, heatmap_legend_side="bottom")
        dev.off()
      }else cat("", file = paste0(HeatmapPath, "差异物过少，结果不具备参考性.txt"), append = TRUE)
    }else cat("", file = paste0(HeatmapPath, "样本数量过少，无法绘制聚类图.txt"), append = TRUE)
  }else cat("", file = paste0(HeatmapPath, "差异物过少，无法绘制聚类图.txt"), append = TRUE)
  
  if(project == "zc"){
    #-----------------------------------------barplot---------------------------------------
    BarplotPath <- paste0(ReportPath, folder,"/Barplot/")
    dir.create(BarplotPath)
    #计算均值&标准差
    Mean <- SD <- c(1:nrow(data_tab1))
    for(j in 1:length(tab)){
      Sample <- data_tab1[, grep(paste0("^", tab[j], "-\\d+$"), colnames(data_tab1))]
      Mean <- data.frame(Mean, rowMeans(Sample, na.rm = T))
      SD <- data.frame(SD, apply(Sample, 1, function(x){sd(x, na.rm = T)}))
    }
    Mean <- Mean[,-1]
    colnames(Mean) <- paste0("Mean_", tab)
    SD <- SD[,-1]
    colnames(SD) <- paste0("SD_", tab)
    bardata <- data.frame(Mean, SD, Note = data_tab1$note, check.names = F)
    colnames(bardata)[1:grouplength] <- tab
    
    # all_barplot
    all_bardata <- bardata[-grep("Total_", rownames(bardata)),]
    pdf(paste0(BarplotPath, "all_barplot_GAP.pdf"), width = nrow(bardata)/3, height = 7)
    par(mgp=c(4,1,0), mar=c(7, 5, 4, 4)+0.1)
    gap.barplot(all_bardata, y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                brk.type = "normal",brk.size = 0.5, brk.lwd = 1.5,min.range= 10,max.fold = 5,
                ratio = 1, cex.error = 0.3, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    png(paste0(BarplotPath, "all_barplot_GAP.png"), width = nrow(bardata), height = 17,units = "cm",res = 600)
    par(mgp=c(4,1,0), mar=c(7, 5, 4, 4)+0.1)
    gap.barplot(all_bardata, y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                brk.type = "normal",brk.size = 0.5, brk.lwd = 1.5,min.range= 10,max.fold = 5,
                ratio = 1, cex.error = 0.3, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.1, note.hight.ratio = 1.1)
    dev.off()
    
    pdf(paste0(BarplotPath, "all_barplot.pdf"), width = nrow(bardata)/3, height = 7)
    par(mgp=c(4,1,0), mar=c(7, 5, 4, 4)+0.1)
    gap.barplot(all_bardata, y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 0.3, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    png(paste0(BarplotPath, "all_barplot.png"), width = nrow(bardata), height = 17,units = "cm",res = 600)
    par(mgp=c(4,1,0), mar=c(7, 5, 4, 4)+0.1)
    gap.barplot(all_bardata, y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 0.3, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    # SFA(C*:0), mufa(C*:1), pufa(C*, >1)
    # SMP barplot
    S_M_P <- bardata[grep("^Total_.*FA$", rownames(bardata)),]
    rownames(S_M_P) <- sub("^Total_", "", rownames(S_M_P))
    
    pdf(paste0(BarplotPath, "S_M_P_barplot.pdf"), width = 10, height = 8)
    par(mgp=c(4,1,0), mar=c(4, 5, 4, 4)+0.1)
    gap.barplot(S_M_P, y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 2, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    png(paste0(BarplotPath, "S_M_P_barplot.png"), width = 16, height = 14, units = "cm", res = 600)
    par(mgp=c(4,1,0), mar=c(4, 5, 4, 4)+0.1)
    gap.barplot(S_M_P, y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 1, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    pdf(paste0(BarplotPath, "SFA_barplot.pdf"), width = 10, height = 8)
    par(mgp=c(4,1,0), mar=c(4, 5, 4, 4)+0.1)
    gap.barplot(S_M_P[rownames(S_M_P)=="SFA",], y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 6, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    png(paste0(BarplotPath, "SFA_barplot.png"), width = 16, height = 14, units = "cm", res = 600)
    par(mgp=c(4,1,0), mar=c(4, 5, 4, 4)+0.1)
    gap.barplot(S_M_P[rownames(S_M_P)=="SFA",], y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 4, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    pdf(paste0(BarplotPath, "MUFA_barplot.pdf"), width = 10, height = 8)
    par(mgp=c(4,1,0), mar=c(4, 5, 4, 4)+0.1)
    gap.barplot(S_M_P[rownames(S_M_P)=="MUFA",], y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 6, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    png(paste0(BarplotPath, "MUFA_barplot.png"), width = 16, height = 14, units = "cm", res = 600)
    par(mgp=c(4,1,0), mar=c(4, 5, 4, 4)+0.1)
    gap.barplot(S_M_P[rownames(S_M_P)=="MUFA",], y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 4, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    pdf(paste0(BarplotPath, "PUFA_barplot.pdf"), width = 10, height = 8)
    par(mgp=c(4,1,0), mar=c(4, 5, 4, 4)+0.1)
    gap.barplot(S_M_P[rownames(S_M_P)=="PUFA",], y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 6, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    png(paste0(BarplotPath, "PUFA_barplot.png"), width = 16, height = 14, units = "cm", res = 600)
    par(mgp=c(4,1,0), mar=c(4, 5, 4, 4)+0.1)
    gap.barplot(S_M_P[rownames(S_M_P)=="PUFA",], y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 4, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    # N3 N6 barplot
    N3_N6 <- bardata[grep("^Total_N[36]$", rownames(bardata)),]
    rownames(N3_N6) <- sub("^Total_", "", rownames(N3_N6))
    
    pdf(paste0(BarplotPath, "N3_N6_barplot.pdf"), width = 10, height = 8)
    par(mgp=c(4,1,0), mar=c(4, 5, 4, 4)+0.1)
    gap.barplot(N3_N6, y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 1, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
    
    png(paste0(BarplotPath, "N3_N6_barplot.png"), width = 16, height = 14, units = "cm", res = 600)
    par(mgp=c(4,1,0), mar=c(4, 5, 4, 4)+0.1)
    gap.barplot(N3_N6, y.cols = 1:grouplength, sd.cols = (grouplength+1):(2*grouplength), col = cbPalette[1:grouplength],
                cex.error = 1, gap = FALSE, ylab = paste0("Concentration(", Unit, ")"),
                upblank.ratio = 1.2, note.hight.ratio = 1.1)
    dev.off()
  }else{
    # 箱线图
    BoxPlotPath <- paste0(ReportPath, folder, "/Boxplot/")
    dir.create(BoxPlotPath)
    
    if(any(Replicated > 2)){
      
      yname <- paste0("Concentration(", Unit, ")")
      BoxplotData <- data.frame(t(SampleData), check.names = F)
      BoxplotData$group <- rep(tab, Replicated)
      bxp.title <- colnames(BoxplotData)
      
      for(m in 1:(ncol(BoxplotData)-1)){
        # filename
        bxp.filename <- bxp.title[m]
        dat <- data.frame(group=BoxplotData$group, Var=BoxplotData[,m], sig=data_tab1$note[m])
        # boxplot
        p <- ggboxplot(
          dat,
          x = "group", y = "Var",
          xlab = "",
          ylab = yname,
          title = bxp.title[m],
          color = "group", palette = "jco",
          bxp.errorbar = T,
          bxp.errorbar.width = 0.15,
          width = 0.3,
          ggtheme = theme_bw())
        
        p <- p + theme(legend.position = "none",
                       panel.grid.minor = element_blank(),
                       panel.grid.major = element_blank(),
                       plot.title = element_text(hjust = 0.5, size = 14),
                       axis.text.x = element_text(size = 11, colour = "black"),
                       axis.text.y = element_text(size = 9.5, colour = "black"),
                       axis.title.y = element_text(margin = margin(0,7,0,0), size = 12)) +
          stat_boxplot(geom = "errorbar", color=Pallet[1:grouplength], width = 0.15) +
          geom_boxplot(aes(color=group), width = 0.3)+
          geom_text(data = dat, aes(x=sum(c(1+grouplength))/2, y=max(dat$Var)+(max(dat$Var)-min(dat$Var))*0.05, label=sig), size=4)
        
        ggsave(filename = paste(BoxPlotPath, paste0(bxp.filename, ".png"), sep = "/"), plot = p, device = "png", width = 13, height = 12, units = "cm", dpi = 300, family="RMN")
        ggsave(filename = paste(BoxPlotPath, paste0(bxp.filename, ".pdf"), sep = "/"), plot = p, device = "pdf", width = 5, height = 5, family="Times")
      }
    }
  }
}

saveWorkbook(wb, paste0(ReportPath, FileName), overwrite = TRUE)
