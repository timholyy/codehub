#参数1：路径

Arg <- commandArgs(T)
path <- as.character(Arg[1])
print(path)
setwd(path)

 # path <- "E:/09.29-非靶更新附件1"
 # setwd(path)

library(openxlsx)
library(stringr)
library(dplyr)
options(stringsAsFactors = FALSE)

wb1 <- createWorkbook()
wb2 <- createWorkbook()
# 读入数据
sheetname <- getSheetNames("neg.xlsx")
folders1 <- sheetname
write.table(folders1, file = "folders1.txt", quote = F, sep = "\t", row.names = F, col.names = F)
for (i in (1:length(sheetname))){
  print(sheetname[i])
  
  data_neg <- read.xlsx(xlsxFile = "neg.xlsx", sheet = i, colNames = T,check.names = F)
  data_pos <- read.xlsx(xlsxFile = "pos.xlsx", sheet = i, colNames = T,check.names = F)
  
  #colnames(data_neg)
  #colnames(data_pos)
  
  data_neg$polarity <- c(rep("neg",nrow(data_neg)))
  data_pos$polarity <- c(rep("pos",nrow(data_pos)))
  data <- rbind(data_neg,data_pos)
  data <- data[order(data$description),]
  
  myupdown<- function(x){
    if (x>1) {
      return("up")
    } else {
      return("down")
    }
  }
  data$updown[!is.na(data$Foldchange)]<-unlist(lapply(data$Foldchange[!is.na(data$Foldchange)],myupdown))
  
  #index <- duplicated(data$description)
  
  data1 <- data[!is.na(data$description) & data$updown == "up",]
  data2 <- data[!is.na(data$description) & data$updown == "down",]
  
  tmp <- intersect(data1$description,data2$description)
  
  data3 <- filter(data,data$description %in% tmp)
  
  
  data4 <- data3 %>% group_by(description) %>% arrange(desc(score), desc(MEAN))
  data4_temp <- data4
  data4_temp$description <- tolower(data4_temp$description)
  index <- duplicated(data4_temp$description)
  data4$description[index] <- NA
  data4$adduct[index] <- NA
  data4 <- as.data.frame(data4)
  
  data_major <- data[!data$description %in% tmp,]
  
  all <- rbind(data_major,data4) 
  halfdata1 <- data.frame(all$name,all$adduct,all$description,all$VIP,all$`Foldchange`,all$`pvalue`,all$`m/z`,all$`rt(s)`)
  colnames(halfdata1)<- c("name","adduct","description","VIP","Fold change","p-value","m/z","rt(s)")
  halfdata2 <-all[,12:ncol(all)-1]
  all_final <- cbind(halfdata1,halfdata2)
  all_final$sig <-  as.factor(ifelse(!is.na(all_final$description) & all_final$`p-value` < 0.1,ifelse(all_final$`p-value` < 0.05,'highsig','sig'),NA))
  
  final_data_neg <- all_final[all_final$polarity == "neg",] 
  final_data_neg <- final_data_neg[order(final_data_neg$sig,final_data_neg$`p-value`),][,1:(ncol(final_data_neg)-2)]
  
  final_data_pos <- all_final[all_final$polarity == "pos",]
  final_data_pos <- final_data_pos[order(final_data_pos$sig,final_data_pos$`p-value`),][,1:(ncol(final_data_pos)-2)]
  
  #10.28新增以description匹配HMDB,C号化合物分类，亚细胞定位
  database <- read.table("E:\\Commoncodes\\03.Non-targeted\\Non-targeted-Routine\\metabo_HMDB_database.txt",sep="\t",header = T,na.strings = "NA",strip.white = TRUE,stringsAsFactors = F,quote = "",fileEncoding = "UTF-8")
  database$name <- tolower(database$name)
  colnames(database)[1] <- "lowername"
  final_data_neg$lowername <-  tolower(final_data_neg$description)
  final_data_pos$lowername <-  tolower(final_data_pos$description)
  final_data_neg <- left_join(final_data_neg,database,by ="lowername")
  final_data_neg <-final_data_neg[,-(ncol(final_data_neg)-7)]
  final_data_pos <- left_join(final_data_pos,database,by ="lowername")
  final_data_pos <- final_data_pos[,-(ncol(final_data_pos)-7)]
  
  
  #输出格式设置
  sty <- createStyle(fontName = "Arial", fontSize = 10)
  stytitle <- createStyle(fontSize = 10, fontName = "Arial",textDecoration = "bold", halign = "left", fgFill = "#CCCCCC")
  #差异标色
  sty_color1 <- createStyle(fgFill="yellow")
  sty_color2 <- createStyle(fgFill="#7EC0EE")
  
  len1 <- nrow(final_data_neg[!is.na(final_data_neg$description) & final_data_neg$`p-value`<0.05,])
  len2 <- nrow(final_data_neg[!is.na(final_data_neg$description) & final_data_neg$`p-value` >=0.05 & final_data_neg$`p-value`<0.1,])
  len3 <- nrow(final_data_pos[!is.na(final_data_pos$description) & final_data_pos$`p-value`<0.05,])
  len4 <- nrow(final_data_pos[!is.na(final_data_pos$description) & final_data_pos$`p-value` >=0.05 & final_data_pos$`p-value`<0.1,])
  
  
  addWorksheet(wb1, sheet = sheetname[i],gridLines = TRUE)
  addStyle(wb1,sheet = sheetname[i],sty,cols = 1:(ncol(final_data_neg)+1),rows = 1:(nrow(final_data_neg)+1),gridExpand = TRUE)
  addStyle(wb1,sheet = sheetname[i],stytitle,cols =1:ncol(final_data_neg),rows =1,gridExpand = TRUE)
  if(len1!=0&len2==0){
    addStyle(wb1, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len1+1), gridExpand = TRUE,stack=TRUE)
  }
  if(len1==0&len2!=0){
    addStyle(wb1, sheet=sheetname[i], sty_color2, cols = 2:3,rows = 2:(len2+1), gridExpand = TRUE,stack=TRUE)
  }
  if(len1!=0&len2!=0){
    addStyle(wb1, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len1+1), gridExpand = TRUE,stack=TRUE)
    addStyle(wb1, sheet=sheetname[i], sty_color2, cols = 2:3,rows = (len1+2):(len2+len1+1), gridExpand = TRUE,stack=TRUE)
  }
  writeData(wb1,sheet = sheetname[i],final_data_neg,colNames=TRUE,rowNames=FALSE)
  setColWidths(wb1, sheet = sheetname[i], cols= 1:ncol(final_data_neg), widths = "auto")
  
  addWorksheet(wb2, sheet = sheetname[i],gridLines = TRUE)
  addStyle(wb2,sheet = sheetname[i],sty,cols = 1:(ncol(final_data_pos)+1),rows = 1:(nrow(final_data_pos)+1),gridExpand = TRUE)
  addStyle(wb2,sheet = sheetname[i],stytitle,cols =1:ncol(final_data_pos),rows =1,gridExpand = TRUE)
  if(len3!=0&len4==0){
    addStyle(wb2, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len3+1), gridExpand = TRUE,stack=TRUE)
  }
  if(len3==0&len4!=0){
    addStyle(wb2, sheet=sheetname[i], sty_color2, cols = 2:3,rows = 2:(len4+1), gridExpand = TRUE,stack=TRUE)
  }
  if(len3!=0&len4!=0){
    addStyle(wb2, sheet=sheetname[i], sty_color1, cols = 2:3,rows = 2:(len3+1), gridExpand = TRUE,stack=TRUE)
    addStyle(wb2, sheet=sheetname[i], sty_color2, cols = 2:3,rows = (len3+2):(len4+len3+1), gridExpand = TRUE,stack=TRUE)
  }
  writeData(wb2,sheet = sheetname[i],final_data_pos,colNames=TRUE,rowNames=FALSE)
  setColWidths(wb2, sheet = sheetname[i], cols= 1:ncol(final_data_pos),widths = "auto")
  
}
# saveWorkbook(wb1,paste("OUTneg.xlsx",sep = ""),overwrite =TRUE)
# saveWorkbook(wb2,paste("OUTpos.xlsx",sep = ""),overwrite =TRUE)
saveWorkbook(wb1,"附件1_2样本NEG.xlsx",overwrite =TRUE)
saveWorkbook(wb2,"附件1_1样本POS.xlsx",overwrite =TRUE)




