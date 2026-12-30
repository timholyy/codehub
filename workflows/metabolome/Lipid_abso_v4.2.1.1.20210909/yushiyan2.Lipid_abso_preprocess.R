#本代码包含定�?+过滤+删除内标Cer(d18:1/12:0)+多元统计分析/单维统计分析出具差异表单
#已经流程�?
#03.19增加QC重量小数�?1�?,新增data自定义name固定
#03.19优化check.xls，保留删掉的内标信息，行数等同before_filter.xls
#06.08增加识别newname,source MVDA_v3.0.R
#待增加无QC的预实验处理
library(addLoging2)
library(dplyr)
library(stringr)
library(openxlsx)
suppressMessages(library(tidyverse))
suppressMessages(library(dplyr))
library(reshape2)
Arg <- commandArgs(T)
path <- as.character(Arg[1])
project <- as.character(tolower(Arg[2]))
addLoging("yushiyan","luzhenyu")
#样本类型 1:固体solid；2:液体liquid；3:细胞cell；
target_pro <- c("s", "l", "c")
type <- grep(project, target_pro)
Unit <- c("ug/g", "ug/mL", "ng")
UNION = Unit[type]
#path <- "E:\\11.28-P190123复旦大学小鼠肝脏脂滴样本脂质组绝对定量预实验"
setwd(path)
print("===============/database/metabolome/Lipid-abso/2.Lipid_abso_preprocess.R=====================")
sty <- createStyle(fontName = "Arial", fontSize = 10)
stytitle <- createStyle(fontSize = 10, fontName = "Arial",textDecoration = "bold", halign = "left", fgFill = "#CCCCCC")
sty_color <- createStyle(fgFill="yellow")

stytitle1 <- createStyle(halign="center",valign="center",fontName = "Times New Roman",fontSize = 10, textDecoration = "bold", fgFill = "#CCCCCC")
sty_center1 <-createStyle(halign="center",valign="center",fontName = "Times New Roman", fontSize = 10, border = "TopBottom", borderColour = "black",borderStyle = "medium")
sty_center2 <-createStyle(halign="center",valign="center",fontName = "Times New Roman", fontSize = 10, border = "TopBottom", borderColour = "grey")
sty_center3 <-createStyle(halign="center",valign="center",fontName = "Times New Roman", fontSize = 10, border = "Bottom", borderColour = "black",borderStyle = "medium")
sty_center4 <-createStyle(halign="center",valign="center",fontName = "Times New Roman",fontSize = 10, border = "TopBottom", borderColour = "black",textDecoration = "bold", fgFill = "#CCCCCC",borderStyle = "medium")

xfile <- dir(pattern = "xlsx")
if("TRUE" %in% grepl("\\~\\$",xfile)){
  xfile <- xfile[-grep("^\\~\\$",xfile)] #删去打开excel时产生的临时文件
}

file_RAW <- xfile[grep("-2.xlsx$",xfile,fixed = F)]
 print(file_RAW)
# file_IS<- xfile[grep("IS",xfile,fixed = F)]
# print(file_IS)
# file_W <- xfile[grep("weight",xfile,fixed = F)]
# print(file_W )

data <- read.xlsx(file_RAW,sheet = 1,startRow = 1,colNames = TRUE,rowNames = FALSE, detectDates = FALSE, skipEmptyRows = TRUE,
                  skipEmptyCols = TRUE, rows = NULL, cols = NULL, check.names = FALSE,
                  namedRegion = NULL, na.strings = "NA", fillMergedCells = FALSE)
#print("===============/databas")
#names(data)[c(1:3,10:12)] <- c("polarity", "LipidIon","LipidGroup","Calmz","IonFormula","RT-(min)")
is <- read.xlsx(file_RAW,sheet = 2,startRow = 1,colNames = TRUE,rowNames = FALSE, detectDates = FALSE, skipEmptyRows = TRUE,
                skipEmptyCols = TRUE, rows = NULL, cols = NULL, check.names = FALSE,
                namedRegion = NULL, na.strings = "NA", fillMergedCells = FALSE)
#print("===============/databas")
# is_ion <-read.xlsx(file_IS,sheet = 1,startRow = 1,colNames = TRUE,rowNames = FALSE, detectDates = FALSE, skipEmptyRows = TRUE,
#                    skipEmptyCols = TRUE, rows = NULL, cols = NULL, check.names = FALSE,
#                    namedRegion = NULL, na.strings = "NA", fillMergedCells = FALSE)
# if(file.exists("newname.xlsx")){
#   newname <- read.xlsx(paste0(path,"/newname.xlsx"), rowNames = F, check.names = F)
#   newname <- newname[,1:2]
#   Name <- melt(newname, id = colnames(newname)[1])
#   inputname <- dplyr::select(Name, colnames(Name)[1], value) %>% dplyr::filter(value != "")
#   names(inputname) <- c("name", "group")
#   inputname <- inputname[order(inputname$group),] #01.07  #保证同一组在表单排序在一�?
# }else{
#   print(colnames(is_ion))
#   samplename <- colnames(is_ion)[grep("[-,\\.]\\d+$", colnames(is_ion))]
#   print(samplename)
#   inputname <- data.frame(name = samplename, group = str_remove(samplename, "-\\d+$"))
#   inputname <- inputname[order(inputname$group),]
# }
# if ("QC" %in% inputname$group){
#   inputname <- rbind(dplyr::filter(inputname, group != "QC"), dplyr::filter(inputname, group == "QC"))
# }
# taball <- unique(inputname$group)
# #sample_list <- colnames(is_ion[,5:ncol(is_ion)]) #获取所有样本信息，包含QC
# sample_list <- inputname$name
# is_ion <- is_ion[which(apply(is_ion[,5:ncol(is_ion)],1,function(x) !all(is.na(x)))),]
# names(is_ion)[1:2] <- c("type", "IS")
# is_sample_pos <- dplyr::filter(is_ion,type == "POS")
# is_sample_pos <- is_sample_pos[,c(-3,-4)]#仅提取有用的正负/IS/样本内标
# 
# weight <- read.xlsx(file_W,sheet = 1,startRow = 1,colNames = TRUE,rowNames = FALSE, detectDates = FALSE, skipEmptyRows = TRUE,
#                     skipEmptyCols = TRUE, rows = NULL, cols = NULL, check.names = FALSE,
#                     namedRegion = NULL, na.strings = "NA", fillMergedCells = FALSE)
# QC_weight <- round(mean(weight[,2],na.rm =TRUE),digits =1)
# match_weight <- match(inputname[inputname$group != "QC",]$name,weight[,1])
# weight <- weight[match_weight,]
# #names(is_sample_pos)[3:5] <- str_replace(names(is_sample_pos)[3:5], pattern = ".pos", replacement = "")
# #统一正负的name
# is_sample_neg <- dplyr::filter(is_ion,type == "NEG")
# is_sample_neg <- is_sample_neg[,c(-3,-4)]
#names(is_sample_neg)[3:5] <- str_replace(names(is_sample_neg)[3:5], pattern = ".neg", replacement = "")
data_is <- left_join(data, is, by = "Class")
#print("===============/databas")
#names(data_is)[1] <- "ms2name"
# data_is$pos_neg <- ifelse(grepl(pattern = "POS", x = data_is$polarity), "POS",
#                           ifelse(grepl(pattern = "NEG", x = data_is$polarity), "NEG", "NA"))
# 
# data_is$lipid <- unlist(lapply(data_is$LipidIon, function(x){
#   tmp <- str_match(x, pattern = "\\)[\\-\\+]\\S+")[1,1]
#   paste0("[", str_replace(tmp, pattern = "\\)", "M"), "]")
# }))
# #write.table(data_is, file = "data_is.xls", sep = "\t", col.names = T, row.names = F, quote = F)
# 
# data_is_res <- dplyr::filter(data_is, (pos != "" & pos_neg == "POS") | (neg != "" & pos_neg == "NEG"))
# data_is_res <- dplyr::filter(data_is_res, IS %in% is_sample_pos$IS | IS %in% is_sample_neg$IS)
# data_is_res <- dplyr::filter(data_is_res, lipid == pos | lipid == neg)
# #write.table(data_is_res, file = "data_is_res0.xls", sep = "\t", col.names = T, row.names = F, quote = F)
# 
# is_sample <- rbind(is_sample_pos, is_sample_neg)
# is_sample$tmp <- paste(is_sample$IS, is_sample$type)
# #write.table(is_sample, file = "is_sample.xls", sep = "\t", col.names = T, row.names = F, quote = F)
# data_is_res$tmp <- paste(data_is_res$IS, data_is_res$pos_neg)
# #write.table(data_is_res, file = "data_is_res.xls", sep = "\t", col.names = T, row.names = F, quote = F)
# data_is_res2 <- left_join(data_is_res, is_sample, by = "tmp")
#write.table(data_is_res2, file = "data_is_res2.xls", sep = "\t", col.names = T, row.names = F, quote = F)
# 
# #data_is_res3 <- na.omit(data_is_res2)
# data_is_res3 <- data_is_res2[complete.cases(data_is_res2$type),]  #type为NA的即为没匹配到IS_xxx.xlsx�?
# #write.table(data_is_res3, file = "data_is_res3.xls", sep = "\t", col.names = T, row.names = F, quote = F)
# 
# res <- data_is_res3
# res_half1 <- res[,1:12]
# res_half3 <- res[,(13+length(sample_list)):(22+length(sample_list))]
# 
# res_exper <- dplyr::select(res, ends_with(".x"))[,-(length(sample_list)+1)]
# res_exper <- res_exper[,order(colnames(res_exper))]
# names(res_exper) <- str_remove(names(res_exper), pattern = "\\.x")
# res_exper <- res_exper[,inputname$name]
# res_exper_IS  <- dplyr::select(res, ends_with(".y"))[,-1]
# res_exper_IS <- res_exper_IS[,order(colnames(res_exper_IS))]
# names(res_exper_IS) <- str_remove(names(res_exper_IS), pattern = "\\.y")
# res_exper_IS <- res_exper_IS[,inputname$name]
# if (length(unique(names(res_exper) == names(res_exper_IS))) != 1){
#   stop("!!!check your sample names")
# }
# res_exper <- res_exper#/res_exper_IS
# #res_exper <- res_exper*res$factor.ng
# names(res_exper) <- str_remove(names(res_exper), pattern = "\\.x")
# 
# #res_QC <- res_exper[,c(grep("QC-\\d+$",colnames(res_exper),fixed=FALSE))]
# res_QC <- res_exper[,as.vector(inputname[which(inputname$group == "QC"),1])]
# res_QC <- res_QC#/QC_weight
# #temp_exper <- res_exper[,-c(grep("QC-\\d+$",colnames(res_exper),fixed=FALSE))]
# temp_exper <- res_exper[,as.vector(inputname[which(inputname$group != "QC"),1])]
# #write.table(temp_exper, file = "temp_exper.xls", sep = "\t", col.names = T, row.names = F, quote = F)
# if (length(unique(names(temp_exper) == weight[,1])) != 1){
#   stop("!!!check your weight names")
# }
# temp_exper <- t(temp_exper)#/weight[,2]
# temp_exper <- t(temp_exper)
# #write.table(temp_exper, file = "temp_exper_2.xls", sep = "\t", col.names = T, row.names = F, quote = F)
# res2 <- cbind(res_half1,temp_exper,res_QC,res_half3)
# 
# write.table(res2, file = "before_filter.xls", sep = "\t", col.names = T, row.names = F, quote = F,na = "")
# #中间结果文件读入
# #res2 <- read.table("result.xls",sep="\t",header=TRUE,quote = "",encoding='UTF-8',check.names=F,as.is =T,stringsAsFactors = FALSE)
# res2$LipidCarbon <- str_replace_all(res2$LipidGroup,"\\)[\\-\\+]\\S+","\\)")
# 
# #正负离子过滤
# meta1 <- dplyr::filter(res2,is.na(prior))
# meta2 <- dplyr::filter(res2,!is.na(prior))
# 
# ms2list <- c()
# Classlist <-  unique(meta2$Class)
# for (i in 1:length(Classlist)){
#   raw <- dplyr::filter(meta2,Class == Classlist[i])
#   Carbonlist <-  unique(raw$LipidCarbon)
#   for (j in 1:length(Carbonlist)){
#     res.dat <- dplyr::filter(raw,LipidCarbon == Carbonlist[j] )
#     if (length(unique(res.dat$pos_neg)) == 1){
#       ms2list <- c(ms2list,res.dat$polarity)  #都为正或负离子则保留
#     }else{
#       res.dat <- res.dat[order(res.dat$`RT-(min)`,decreasing = TRUE),]
#       res.dat$var_up <- c(NA,abs(diff(res.dat$`RT-(min)`,1)))
#       res.dat <- res.dat[order(res.dat$`RT-(min)`),]
#       res.dat$var_down <- c(NA,diff(res.dat$`RT-(min)`,1))
#       res.dat1 <- dplyr::filter(res.dat,(var_up <0.1|var_down <0.1) & prior != lipid)  #剔除�?
#       res.dat  <- dplyr::filter(res.dat,!(res.dat$polarity %in% res.dat1$polarity))  #保留�?
#       ms2list <- c(ms2list,res.dat$polarity)
# 
#     }
#   }
# }
# meta3 <- dplyr::filter(meta2,polarity %in% ms2list)
#write.table(meta3, file = "final-yes.xls", sep = "\t", col.names = T, row.names = F, quote = F,na = "")
meta_out <- data_is#rbind(meta3,meta1)

#去除内标，暂时规�?
# meta_out$deleIS <- str_replace_all(meta_out$LipidIon,"\\)[\\-\\+]\\S+","\\)")
# meta_out_deleis <-  dplyr::filter(meta_out,deleIS == "Cer(d18:1/12:0)")[,-ncol(meta_out)]  #删除掉的内标
# meta_out_deleis$dele <- rep("deleis",nrow(meta_out_deleis))
# meta_out <- dplyr::filter(meta_out,deleIS != "Cer(d18:1/12:0)")[,-ncol(meta_out)]
meta_out <- meta_out[c(1:(ncol(meta_out)-7))]
meta_out$unit = rep(UNION,nrow(meta_out))
#write.table(meta_out, file = "final-out.xls", sep = "\t", col.names = T, row.names = F, quote = F,na = "")
# 
bb = createWorkbook()
addWorksheet(bb, sheet = "1",gridLines = TRUE)
writeData(bb,sheet ="1",meta_out,colNames=TRUE,rowNames=FALSE)
saveWorkbook(bb,"附件1.Lipidomics表.xlsx",overwrite =TRUE)

# meta4 <-dplyr::filter(meta2,!(polarity %in% ms2list))
# #write.table(meta4, file = "final-no.xls", sep = "\t", col.names = T, row.names = F, quote = F,na = "")
# meta4$dele <- rep("dele",nrow(meta4))
# meta_out$dele <- rep("remain",nrow(meta_out))
# meta_check <- rbind(meta4,meta_out)
# meta_check <- rbind(meta_check,meta_out_deleis)
# meta_check <- arrange(meta_check,desc(meta_check$LipidCarbon), desc(meta_check$`RT-(min)`))
# write.table(meta_check, file = "check.xls", sep = "\t", col.names = T, row.names = F, quote = F,na = "")


normdata <- meta_out
#norm before MVDA
# normsum <- function(data_in){
#   datax <- data_in
#   #datax <- datax[,c(grep("-\\d+$",colnames(datax),fixed=FALSE))]
#   datax <- datax[,as.vector(inputname$name)]
#   datax <-sapply(datax, as.numeric)
#   datax <- as.matrix(datax)
#   Sum <- apply(datax,2,sum,na.rm = TRUE) 
#   for (i in 1:length(datax[1,])){
#     datax[,i] <- datax[,i]/Sum[i]*1000
#   }
#   rownames(datax) <- data_in$name
#   #datax <- datax[,order(colnames(datax))]
#   datax <- as.data.frame(datax)
#   datax$polarity <- data_in[,1]
#   datax$mz <- data_in$Calmz
#   datax$rt <- data_in$`RT-(min)`
#   datax <- data.frame(datax[,(ncol(datax)-2):ncol(datax)],datax[,1:(ncol(datax)-3)],check.names = F)
#   colnames(datax) <- str_replace_all(colnames(datax),"\\.","-")
#   return(datax)
# }
# 
# normdata <- normsum(all_exper)
wb <- createWorkbook()
addWorksheet(wb, sheet = "normeddata_for_simca",gridLines = TRUE)
addStyle(wb,sheet = "normeddata_for_simca",sty,cols = 1:(ncol(normdata)+1),rows = 1:(nrow(normdata)+1),gridExpand = TRUE)
writeData(wb,sheet ="normeddata_for_simca",normdata,colNames=TRUE,rowNames=FALSE)
setColWidths(wb, sheet ="normeddata_for_simca", cols =1:ncol(normdata), widths = 10)
saveWorkbook(wb,"normeddata_for_simca.xlsx",overwrite =TRUE)
write.table(normdata ,file="normeddata_for_simca.xls",sep="\t",na="",row.names=FALSE, col.names = TRUE)   #out for check with software SIMCA

