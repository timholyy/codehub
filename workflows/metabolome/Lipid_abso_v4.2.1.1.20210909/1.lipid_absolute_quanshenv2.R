# if(!require(pacman)){
#   install.packages("pacman")
# }
library(openxlsx)
library(dplyr)
library(readr)
library(data.table)
library(tidyr)
library(tibble)
library(DataCombine)
#setwd("~/Downloads/APT/huang/绝对定量/demo")
# Arg <- commandArgs(T)
# path <- as.character(Arg[1])
# # #path <- "E:\\11.28-P190123复旦大学小鼠肝脏脂滴样本脂质组绝对定量预实验"
#setwd(path)
print("===============/database/metabolome/Lipid-abso/1.Lipid_absolute_quan.R=====================")
project_name <- substr(dir()[grep('ms2',dir())][1], 1,12)
ppms2 <- dir()[grep("ms2",dir(),fixed = F)][2]
pnms2 <- dir()[grep("ms2",dir(),fixed = F)][1]
pos <- fread(ppms2)
pos <- setDF(pos)

#检测ms2文件中是否存在FA4列
if(!'FA4'%in%colnames(pos)){
  f4 <- data.frame(FA4=1:nrow(pos))
  pos <- pos %>% add_column(f4$FA4,.after = 'FA3')
  colnames(pos)[which(colnames(pos)=="f4$FA4")]='FA4'
  pos$FA4 <- 0
}
pos = pos[pos$Class != "FA",]
pos = pos[pos$FattyAcid != "()"&pos$FattyAcid != "(0:0)",]
neg <- fread(pnms2)
neg <- setDF(neg)
if(!'FA4'%in%colnames(neg)){
  f4 <- data.frame(FA4=1:nrow(neg))
  neg <- neg %>% add_column(f4$FA4,.after = 'FA3')
  colnames(neg)[which(colnames(neg)=="f4$FA4")]='FA4'
  neg$FA4 <- 0
}
neg = neg[neg$Class != "FA",]
neg = neg[neg$FattyAcid != "()"&neg$FattyAcid != "(0:0)",]
after_pre_pos <- fread("data_after_pre pos.csv")
after_pre_pos <- setDF(after_pre_pos)
#判断mz和rt是否被读取为字符型向量
if(is.character(after_pre_pos$mz)){
  after_pre_pos$mz <- as.numeric(after_pre_pos$mz)
}
if(is.character(after_pre_pos$rt)){
  after_pre_pos$rt <- as.numeric(after_pre_pos$rt)
}
after_pre_pos$rt <- after_pre_pos$rt/60#将保留时间转换为分钟

#after_pre_pos$ms1name_new <- paste('M',round(after_pre_pos$mz,0),'T',round(after_pre_pos$rt,0),sep = '')
#
after_pre_neg <- fread("data_after_pre neg.csv")
after_pre_neg <- setDF(after_pre_neg)
if(is.character(after_pre_neg$mz)){
  after_pre_neg$mz <- as.numeric(after_pre_neg$mz)
}
if(is.character(after_pre_neg$rt)){
  after_pre_neg$rt <- as.numeric(after_pre_neg$rt)
}
after_pre_neg$rt <- after_pre_neg$rt/60
#after_pre_neg$ms1name_new <- paste('M',round(after_pre_neg$mz,0),'T',round(after_pre_neg$rt,0),sep = '')
#
pn_file <- paste(project_name,'pos and neg-1.xlsx')

print("###############  pos and neg-1 .xlsx")
#合并ms1和ms2信息，去掉没有被鉴定的feature
both <- rbind(after_pre_pos[match(intersect(after_pre_pos$ms2name,pos$name),after_pre_pos$ms2name),],#根据name和name2提取脂质峰面???
              after_pre_neg[match(intersect(after_pre_neg$ms2name,neg$name),after_pre_neg$ms2name),])
both_ms2 <- rbind(pos[match(intersect(after_pre_pos$ms2name,pos$name),pos$name),],#根据name和name2提取脂质峰面???
                  neg[match(intersect(after_pre_neg$ms2name,neg$name),neg$name),])
##判断项目分组数目，目前只支持十组一下分析，删除检测到peak小于该组一半的peak，便于单变量分析
if(which(colnames(both)=='maxint')-which(colnames(both)=='npeaks')!=2){

  if("QC" %in% colnames(both)){
  #remove peak less than 1/2
  # groups <- which(colnames(both)=='QC')-which(colnames(both)=='npeaks')-1
  # groups <- 1:groups
  QCC<- both[,which(colnames(both)=='QC')]
  both<- both[,-which(colnames(both)=='QC')]
  both <- both %>% add_column(QCC,.before = 'maxint')
    # group = 1
  if(which(colnames(both)=='QCC')-which(colnames(both)=='npeaks')==2){
    ab <- which(as.numeric(both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2)
  }

  # group = 2
  if(which(colnames(both)=='QCC')-which(colnames(both)=='npeaks')==3){
    ab <- which(as.numeric(both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+2])<as.numeric(max(both[,which(colnames(both)=='npeaks')+2]))/2)
  }
  #group=3
  if(which(colnames(both)=='QCC')-which(colnames(both)=='npeaks')==4){
    ab <- which(as.numeric(both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+2])<as.numeric(max(both[,which(colnames(both)=='npeaks')+2]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+3])<as.numeric(max(both[,which(colnames(both)=='npeaks')+3]))/2)
  }
  #group=4
  if(which(colnames(both)=='QCC')-which(colnames(both)=='npeaks')==5){
    ab <- which(as.numeric(both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+2])<as.numeric(max(both[,which(colnames(both)=='npeaks')+2]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+3])<as.numeric(max(both[,which(colnames(both)=='npeaks')+3]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+4])<as.numeric(max(both[,which(colnames(both)=='npeaks')+4]))/2)
  }
  #group=5
  if(which(colnames(both)=='QCC')-which(colnames(both)=='npeaks')==6){
    ab <- which(as.numeric(both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+2])<as.numeric(max(both[,which(colnames(both)=='npeaks')+2]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+3])<as.numeric(max(both[,which(colnames(both)=='npeaks')+3]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+4])<as.numeric(max(both[,which(colnames(both)=='npeaks')+4]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+5])<as.numeric(max(both[,which(colnames(both)=='npeaks')+5]))/2)
  }
  #group=6
  if(which(colnames(both)=='QCC')-which(colnames(both)=='npeaks')==7){
    ab <- which(as.numeric(both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+2])<as.numeric(max(both[,which(colnames(both)=='npeaks')+2]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+3])<as.numeric(max(both[,which(colnames(both)=='npeaks')+3]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+4])<as.numeric(max(both[,which(colnames(both)=='npeaks')+4]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+5])<as.numeric(max(both[,which(colnames(both)=='npeaks')+5]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+6])<as.numeric(max(both[,which(colnames(both)=='npeaks')+6]))/2)
  }
  #group=7
  if(which(colnames(both)=='QCC')-which(colnames(both)=='npeaks')==8){
    ab <- which(as.numeric(both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+2])<as.numeric(max(both[,which(colnames(both)=='npeaks')+2]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+3])<as.numeric(max(both[,which(colnames(both)=='npeaks')+3]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+4])<as.numeric(max(both[,which(colnames(both)=='npeaks')+4]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+5])<as.numeric(max(both[,which(colnames(both)=='npeaks')+5]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+6])<as.numeric(max(both[,which(colnames(both)=='npeaks')+6]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+7])<as.numeric(max(both[,which(colnames(both)=='npeaks')+7]))/2)
  }
  #group=8
  if(which(colnames(both)=='QCC')-which(colnames(both)=='npeaks')==9){
    ab <- which(as.numeric(both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+2])<as.numeric(max(both[,which(colnames(both)=='npeaks')+2]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+3])<as.numeric(max(both[,which(colnames(both)=='npeaks')+3]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+4])<as.numeric(max(both[,which(colnames(both)=='npeaks')+4]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+5])<as.numeric(max(both[,which(colnames(both)=='npeaks')+5]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+6])<as.numeric(max(both[,which(colnames(both)=='npeaks')+6]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+7])<as.numeric(max(both[,which(colnames(both)=='npeaks')+7]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+8])<as.numeric(max(both[,which(colnames(both)=='npeaks')+8]))/2)
  }
  #group=9
  if(which(colnames(both)=='QCC')-which(colnames(both)=='npeaks')==10){
    ab <- which(as.numeric(both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+2])<as.numeric(max(both[,which(colnames(both)=='npeaks')+2]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+3])<as.numeric(max(both[,which(colnames(both)=='npeaks')+3]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+4])<as.numeric(max(both[,which(colnames(both)=='npeaks')+4]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+5])<as.numeric(max(both[,which(colnames(both)=='npeaks')+5]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+6])<as.numeric(max(both[,which(colnames(both)=='npeaks')+6]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+7])<as.numeric(max(both[,which(colnames(both)=='npeaks')+7]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+8])<as.numeric(max(both[,which(colnames(both)=='npeaks')+8]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+9])<as.numeric(max(both[,which(colnames(both)=='npeaks')+9]))/2)
  }
  #group=10
  if(which(colnames(both)=='QCC')-which(colnames(both)=='npeaks')==11){
    ab <- which((both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+2])<as.numeric(max(both[,which(colnames(both)=='npeaks')+2]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+3])<as.numeric(max(both[,which(colnames(both)=='npeaks')+3]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+4])<as.numeric(max(both[,which(colnames(both)=='npeaks')+4]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+5])<as.numeric(max(both[,which(colnames(both)=='npeaks')+5]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+6])<as.numeric(max(both[,which(colnames(both)=='npeaks')+6]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+7])<as.numeric(max(both[,which(colnames(both)=='npeaks')+7]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+8])<as.numeric(max(both[,which(colnames(both)=='npeaks')+8]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+9])<as.numeric(max(both[,which(colnames(both)=='npeaks')+9]))/2|
                  as.numeric(both[,which(colnames(both)=='npeaks')+10])<as.numeric(max(both[,which(colnames(both)=='npeaks')+10]))/2)
  }
  
  ########
  both <- both[-c(ab),]#
  ############################
  both_ms2 <- both_ms2[-c(ab),]


  }else{  # "qc" 不在 colnames中


    if(which(colnames(both)=='maxint')-which(colnames(both)=='npeaks')==3){
        ab <- which((both[,which(colnames(both)=='npeaks')+1])<as.numeric(max(both[,which(colnames(both)=='npeaks')+1]))/2|
              as.numeric(both[,which(colnames(both)=='npeaks')+2])<as.numeric(max(both[,which(colnames(both)=='npeaks')+2]))/2)
      }
      
      ########
      both <- both[-c(ab),]#
      ############################
      both_ms2 <- both_ms2[-c(ab),]





  }
}



print("###############11111")
colnames(both_ms2) <- c('polarity','LipidIon','LipidGroup','Class','FattyAcid','FA1','FA2','FA3','FA4','Calmz','IonFormula','RT-(min)')
iso <- which(colnames(both)=='isotopes')-1
ff <- which(colnames(both)=='from.file')
both <- cbind(both_ms2,both[,-c(1:iso,(iso+2):ff)])
#去重和定量计算之前的文件
openxlsx::write.xlsx(both,pn_file)

Ira <- openxlsx::read.xlsx("IS_rt_actual.xlsx") %>% .[,-6] #%>% #实验端内标rt
Ira <- Ira[!is.na(Ira$IS.Spiked),]
# Ira$Adduct <- gsub('-H','+H',Ira$Adduct)
# Ira<-separate(Ira,Adduct,into = c("lipid","adduct"),sep = '\\+')# 去除离子形态标???
Ira <- Ira[order(Ira$IS.Spiked),]
# write.csv(Ira,'Ira.csv')
####
Ip <- openxlsx::read.xlsx("IS_prior.xlsx")#
Ip$IS_name <- Ip$IS_adduct
Ip$IS_adduct <- gsub('-H','+H',Ip$IS_adduct)
Ip<-separate(Ip,IS_adduct,into = c("lipid","adduct"),sep = '\\+')# 去除离子形态标???
Ip <- Ip[order(Ip$lipid),]
# write.csv(Ip,'Ip.csv')
##
rt11 <- NULL
for (i in 1:nrow(Ira)) {
  rt22 <- NULL
  rtr <- rep(Ira$`rt-actual`[i],which(Ip$lipid==Ira$IS.Spiked[i]) %>% length())
  rt22 <- c(rt22,rtr)
  rt11 <- c(rt11,rt22)
}
Ip$rt <- rt11#更新IS_prior中的内标rt
#detech_IS <- Ip
detech_IS_pos <- Ip[which(Ip$polarity=='POS'),]
detech_IS_pos$name <- paste('M',ceiling(detech_IS_pos$mz),'T',ceiling(detech_IS_pos$rt),'_POS',sep = '')
detech_IS_neg <- Ip[which(Ip$polarity=='NEG'),]
detech_IS_neg$name <- paste('M',ceiling(detech_IS_neg$mz),'T',ceiling(detech_IS_neg$rt),'_NEG',sep = '')
#write.csv(detech_IS_neg,'detech_IS_neg.csv')
#####################################mz###########################计算内标ppm
IS1 <- NULL
for (i in 1:nrow(detech_IS_pos)) {
  IS2 <- NULL
  mz <- (after_pre_pos$mz-detech_IS_pos$mz[i])/detech_IS_pos$mz[i]*10^6 
  IS <- cbind(IS2,abs(mz))
  IS1 <- cbind(IS1,IS)
}
colnames(IS1) <- detech_IS_pos$IS_name
rownames(IS1) <- after_pre_pos$name

IS1_neg <- NULL
for (i in 1:nrow(detech_IS_neg)) {
  IS2_neg <- NULL
  mz <- (after_pre_neg$mz-detech_IS_neg$mz[i])/detech_IS_neg$mz[i]*10^6 
  IS_neg <- cbind(IS2_neg,abs(mz))
  IS1_neg <- cbind(IS1_neg,IS_neg)
}
colnames(IS1_neg) <- detech_IS_neg$IS_name
rownames(IS1_neg) <- after_pre_neg$name
#####################################rt##########################计算rt差???

rt1 <- NULL
for (i in 1:nrow(detech_IS_pos)) {
  rt2 <- NULL
  rt <- (after_pre_pos$rt-detech_IS_pos$rt[i])
  ISrt <- cbind(rt2,abs(rt))
  rt1 <- cbind(rt1,ISrt)
}
colnames(rt1) <- paste(detech_IS_pos$IS_name,'rt',sep = '_')
rownames(rt1) <- after_pre_pos$name
#

rt1_neg <- NULL
for (i in 1:nrow(detech_IS_neg)) {
  rt2_neg <- NULL
  rt <- (after_pre_neg$rt-detech_IS_neg$rt[i])
  rt_neg <- cbind(rt2_neg,abs(rt))
  rt1_neg <- cbind(rt1_neg,rt_neg)
}
colnames(rt1_neg) <- paste(detech_IS_neg$IS_name,'rt',sep = '_')
rownames(rt1_neg) <- after_pre_neg$name
################################################################识别内标，ppm<5,rt<0.15min
pos_IS <- cbind(IS1,rt1) %>% as_tibble()
rownames(pos_IS) <- rownames(IS1)
ISp_num=ncol(IS1)
#
isnp <- c(paste('IS',seq(1,ISp_num),sep = ''),paste('ISrt',seq(1,ISp_num),sep = ''))
colnames(pos_IS) <- isnp
pos_IS_name <- dplyr::filter(pos_IS, IS1< 5&ISrt1<0.15|IS2< 5&ISrt2<0.15|IS3< 5&ISrt3<0.15|IS4< 5&ISrt4<0.15|
                               IS5< 5&ISrt5<0.15|IS6< 5&ISrt6<0.15|IS7< 5&ISrt7<0.15|IS8< 5&ISrt8<0.15|
                               IS9< 5&ISrt9<0.15|IS10< 5&ISrt10<0.15|IS11< 5&ISrt11<0.15|IS12< 5&ISrt12<0.15|
                               IS13< 5&ISrt13<0.15|IS14< 5&ISrt14<0.15|IS15< 5&ISrt15<0.15|IS16< 5&ISrt16<0.15|
                               IS17< 5&ISrt17<0.15|IS18< 5&ISrt18<0.15|IS19< 5&ISrt19<0.15|IS20< 5&ISrt20<0.15|
                               IS21< 5&ISrt21<0.15|IS22< 5&ISrt22<0.15|IS23< 5&ISrt23<0.15|IS24< 5&ISrt24<0.15|
                               IS25< 5&ISrt25<0.15|IS26< 5&ISrt26<0.15|IS27< 5&ISrt27<0.15|IS28< 5&ISrt28<0.15|
                               IS29< 5&ISrt29<0.15|IS30< 5&ISrt30<0.15|IS31< 5&ISrt31<0.15|IS32< 5&ISrt32<0.15|
                               IS33< 5&ISrt33<0.15|IS34< 5&ISrt34<0.15|IS35< 5&ISrt35<0.15|IS36< 5&ISrt36<0.15) %>% rownames()
#filter_all(any_vars())
neg_IS <- cbind(IS1_neg,rt1_neg) %>% as_tibble()
rownames(neg_IS) <- rownames(IS1_neg)
ISn_num=ncol(IS1_neg)
#

print("###############22222222222")
isnn <- c(paste('IS',seq(1,ISn_num),sep = ''),paste('ISrt',seq(1,ISn_num),sep = ''))
colnames(neg_IS) <- isnn
neg_IS_name <- dplyr::filter(neg_IS, IS1< 5&ISrt1<0.15|IS2< 5&ISrt2<0.15|IS3< 5&ISrt3<0.15|IS4< 5&ISrt4<0.15|
                               IS5< 5&ISrt5<0.15|IS6< 5&ISrt6<0.15|IS7< 5&ISrt7<0.15|IS8< 5&ISrt8<0.15|
                               IS9< 5&ISrt9<0.15|IS5< 5&ISrt5<0.15|IS11< 5&ISrt11<0.15|IS12< 5&ISrt12<0.15|
                               IS13< 5&ISrt13<0.15|IS14< 5&ISrt14<0.15|IS15< 5&ISrt15<0.15|IS16< 5&ISrt16<0.15|
                               IS17< 5&ISrt17<0.15|IS18< 5&ISrt18<0.15|IS19< 5&ISrt19<0.15|IS20< 5&ISrt20<0.15) %>% rownames()
#根据peak name从原始数据中提取内标峰
pos_IS_area <- after_pre_pos[match(pos_IS_name,after_pre_pos$name),]
#pos_IS_area$rt <- ceiling(pos_IS_area$rt,2)
pos_IS_area$name <- paste('M',ceiling(pos_IS_area$mz),'T',ceiling(pos_IS_area$rt),'_POS',sep = '')
#pos_IS_area$IS <- data.frame(colnames(IS1))
neg_IS_area <- after_pre_neg[match(neg_IS_name,after_pre_neg$name),]
#neg_IS_area$rt <- ceiling(neg_IS_area$rt,2)
neg_IS_area$name <- paste('M',ceiling(neg_IS_area$mz),'T',ceiling(neg_IS_area$rt),'_NEG',sep = '')
#分开匹配内标脂质分子
# Ip_pos <- Ip[which(Ip$polarity=='POS'),]
# Ip_pos$name <- paste('M',round(Ip_pos$mz,0),'T',round(Ip_pos$rt,1),'_POS',sep = '')
# Ip_neg <- Ip[-which(Ip$polarity=='POS'),]
# Ip_neg$name <- paste('M',round(Ip_neg$mz,0),'T',round(Ip_neg$rt,1),'_NEG',sep = '')
IS_area1 <- rbind(pos_IS_area,neg_IS_area)
#IS_area1$rt <- IS_area1$rt/60
Ip <- rbind(detech_IS_pos,detech_IS_neg)
#neg_IS_area$IS <- colnames(IS1_neg)
# IS_area <- rbind(pos_IS_area,neg_IS_area)
IS_area1 <- cbind(data.frame(IS=1:nrow(IS_area1)),IS_area1)#增加一列用来更新IS名称
#根据IS prior文件更新内标名称
IS_area1$IS[match(intersect(IS_area1$name,Ip$name),IS_area1$name)] = Ip$IS_name[match(intersect(IS_area1$name,Ip$name),Ip$name)]#将检测到到内标名称添加到新列
sdf <- substr(setdiff(IS_area1$name,Ip$name),1,4)
if(length(sdf)!=0){
  ip1 <- NULL
  for (i in 1:length(sdf)) {
    ip2 <- NULL
    ipn <- grep(sdf[i],Ip$name)
    ip2 <- c(ip2,ipn)
    ip1 <- c(ip1,ip2)
  }
  IS_area1$IS[match(setdiff(IS_area1$name,Ip$name),IS_area1$name)] = Ip$IS_name[ip1]
}
extrac_IS <- paste('IS_',substr(project_name,nchar(project_name)-3,nchar(project_name)),'.csv',sep = '')#生成内标文件???
# lIS <- c('PS','PI','PA','LPE','PG','Cer')#内标种类
# lIS1 <- c('PC','PC','PC','LPC','PC','PC')
IS_area1$X <- IS_area1$IS
colnames(IS_area1)[3] <- NA
ff <- which(colnames(IS_area1)=="from.file")
IS_area1 <- IS_area1[,-c(1,4,6,7,9:ff)]
write.csv(IS_area1,extrac_IS,row.names = F)

print("###############333333333333")
pp <- both
#pp <- openxlsx::read.xlsx("P20201103885 pos and neg-1.xlsx")
# colnames(pp)[which(colnames(pp)=='forward')] <- 'LipidIon'
# colnames(pp)[which(colnames(pp)=='reverse')] <- 'LipidGroup'
df <- pp %>% add_column(pp$LipidGroup,.before = 'polarity')
colnames(df)[1]='lipid'
df<-separate(df,lipid,into = c("lipid","adduct"),sep = '\\)')# 去除离子形态标???
#openxlsx::write.xlsx(df,'before_dup.xlsx')
# df <- openxlsx::read.xlsx('before_dup.xlsx')
####################################################################################提取重复脂质
#write_csv(df,'df.csv')
dd <- unique(df$lipid[which(duplicated(df$lipid))])#提取重复脂质
d1 <- NULL
for (i in 1:length(dd)) {
  d2 <- NULL
  d3 <- which(df$lipid==dd[i])
  d2 <- c(d2,d3)
  d1 <- c(d1,d2)
}
unique_lipid <- df[-d1,]#不重复的脂质
duplicate_lipid <- df[d1,]#重复脂质，应继续提取rt<0.15的重复脂???
#write_csv(duplicate_lipid,'duplicate_lipid_raw.csv')
colnames(duplicate_lipid)[which(colnames(duplicate_lipid) == "RT-(min)")] <- 'rt'
duplicate_lipid <- duplicate_lipid[order(duplicate_lipid$lipid),] %>% 
  dplyr::group_by(lipid) %>%
  dplyr::arrange(rt, .by_group = TRUE) %>% 
  as.data.frame()
##################################################rm rt <0.15min
df20 <- duplicate_lipid %>%
  dplyr::group_by(lipid)%>%
  dplyr::summarize(dist=diff(rt)) %>%
  as.data.frame()
#write.csv(df20,'df20.csv')
sp <- table(duplicate_lipid$lipid) %>%
  as.data.frame
#library(DataCombine)
xx <- matrix(rep(8,2),ncol=2)
colnames(xx)=colnames(df20)
df20 <- rbind(xx,df20)
#sq=cumsum(sp$Freq)+1
#nr <- NULL
for (i in cumsum(sp$Freq)) {
  #nr1 <- NULL
  df20 <- InsertRow(df20, NewRow = xx, RowNum = i+1)
  #nr2 <- NULL
}
print("###############4444444444444")
dfa <- cbind(df20[-c(nrow(df20)-1,nrow(df20)),],duplicate_lipid)
colnames(dfa)[1] <- "lp"
#write.csv(dfa,'dfa.csv')
q1 <- which(dfa$dist==0)

#
q2<- which(dfa$dist>0&dfa$dist<8)

unique_dup <-  dfa[-unique(c(q1,q1-1,q2,q2-1)),]
# write.csv(unique_dup,'unique_dup.csv')
#  o('unique_dup.csv')
dup_lipid <- dfa[unique(c(q1,q1-1,q2,q2-1)),]
dup_lipid$polarity <- gsub("[^\\D.]", "", dup_lipid$polarity, perl = TRUE)#去掉pos和neg前的数字
dup_lipid$polarity <- toupper(dup_lipid$polarity)
# write.csv(dup_lipid,'dup_lipid.csv')
# o('dup_lipid.csv')
#write_csv(unique_lipid,'unique_lipid.csv')
prior <- read.xlsx("IS_prior.xlsx",sheet = 2)
#openxlsx::write.xlsx(duplicate_lipid,'dup.xlsx')
#duplicate_lipid <- read.xlsx('dup.xlsx')
###判断在不同离子模式下的重复性情况
ll <- unique(dup_lipid$lipid) #%>%
both1 <- data.frame(NULL)
one1 <- data.frame(NULL)
for (i in 1:length(ll)) {
  both2 <- data.frame(NULL)
  one2 <- data.frame(NULL)
  num <- which(dup_lipid$lipid==ll[i])
  pss <- grep('POS',dup_lipid$polarity[which(dup_lipid$lipid==ll[i])])
  ng <- grep('NEG',dup_lipid$polarity[which(dup_lipid$lipid==ll[i])])
  if(length(pss)&length(ng)!=0){   #提取正负离子都存在的
    bot <- dup_lipid[num,]
    both2 <- rbind(both2,bot)
    both1 <- rbind(both1,both2)
  }else{  #只存在一种模式的
    one <- dup_lipid[num,]
    one2 <- rbind(one2,one)
    one1 <- rbind(one1,one2)
  }
}
print("###############555555555555")
#write_csv(both1,'pn.csv')
########remove duplicate in double-mode
if(nrow(both1)!=0){
  print("(nrow(both1)!=0")
  dff<-separate(both1,lipid,into = c("classs","num"),sep = '\\(')# 形成class???
  print(unique(dff$classs))
  prior_inter <- prior[,c(1,7)][!is.na(prior$prior_inter),]
  print("#####出现定量正负离子重复H+class情况，请删除HER开头的class################## prior_inter$Class ")
  print(unique(prior_inter$Class))
  print("###############################yinggai duoyidian####")
  print(unique(dff$classs))
  
  n1 <- data.frame(NULL)
  for (i in 1:nrow(dff)) {
    n2 <- data.frame(NULL)
    nn <- prior_inter[which(prior_inter$Class==dff$classs[i]),]
    n2 <- rbind(n2,nn)
    n1 <- rbind(n1,n2)
  }
  dfe <- dff %>% add_column(n1,.after = 'classs')
  dfe$prior_inter <- toupper(dfe$prior_inter)
  dfe$classs <- both1$lipid
  colnames(dfe)[which(colnames(dfe)=='classs')] <- 'lipid'
  #write_csv(dfe,'dfe.csv')
  dfe$polarity <- gsub("[^\\D.]", "", dfe$polarity, perl = TRUE)#去掉pos和neg前的数字
  dfe$polarity <- toupper(dfe$polarity)
  rm_du <- dfe[-which(dfe$polarity!= dfe$prior_inter),]#去掉不是优先级的离子模式
  ########合并one1和rm_du
  duplicate_lipid <- rbind(one1,rm_du[,-c(4:6)])##########最终的重复脂质，LipidGroup（不包含离子形态标识）且RT列差???<0.15min
}else{
  duplicate_lipid <- one1
}
rm_dup <- aggregate(duplicate_lipid[,-c(1:17)],by=list(duplicate_lipid$lipid),sum,drop = FALSE)
if(ncol(duplicate_lipid)==18){
  colnames(rm_dup)[2] <- colnames(duplicate_lipid)[18]
}
##keep prior adduct
duplicate_lipid$polarity <- gsub("[^\\D.]", "", duplicate_lipid$polarity, perl = TRUE)#去掉pos和neg前的数字
duplicate_lipid$polarity <- toupper(duplicate_lipid$polarity)
dup_lipid_pos <- duplicate_lipid[which(duplicate_lipid$polarity=='POS'),]
dup_lipid_neg <- duplicate_lipid[which(duplicate_lipid$polarity=='NEG'),]
print("##############666666666666")
####################
if(length(grep("AcCa",dup_lipid_pos$Class))!=0){
  AcCa <- dup_lipid_pos[grep("AcCa",dup_lipid_pos$Class),]
  if(length(grep("H$",AcCa$LipidGroup))!=0){
    pr <- grep("H$",AcCa$LipidGroup)
  }else if(length(grep("NH4",AcCa$LipidGroup))!=0){
    pr <- grep("NH4",AcCa$LipidGroup)
  }else{pr <- grep("Na",AcCa$LipidGroup)}
  AcCa <- AcCa[pr,]
}else{AcCa <- NULL}
####################
if(length(grep("AGlcSiE",dup_lipid_pos$Class))!=0){
  AGlcSiE <- dup_lipid_pos[grep("AGlcSiE",dup_lipid_pos$Class),]
  if(length(grep("NH4",AGlcSiE$LipidGroup))!=0){
    pr <- grep("NH4",AGlcSiE$LipidGroup)
  }else if(length(grep("Na",AGlcSiE$LipidGroup))!=0){
    pr <- grep("Na",AGlcSiE$LipidGroup)
  }else{pr <- grep("H$",AGlcSiE$LipidGroup)}
  AGlcSiE <- AGlcSiE[pr,]
}else{AGlcSiE <- NULL}
####################
if(length(grep("^Cer$",dup_lipid_pos$Class))!=0){
  Cer <- dup_lipid_pos[grep("^Cer$",dup_lipid_pos$Class),]
  if(length(grep("H$",Cer$LipidGroup))!=0){
    pr <- grep("H$",Cer$LipidGroup)
  }else if(length(grep("NH4",Cer$LipidGroup))!=0){
    pr <- grep("NH4",Cer$LipidGroup)
  }else{pr <- grep("Na",Cer$LipidGroup)}
  Cer <- Cer[pr,]
}else{Cer <- NULL}
####################
if(length(grep("^CerG1$",dup_lipid_pos$Class))!=0){
  CerG1 <- dup_lipid_pos[grep("^CerG1$",dup_lipid_pos$Class),]
  if(length(grep("NH4",CerG1$LipidGroup))!=0){
    pr <- grep("NH4",CerG1$LipidGroup)
  }else if(length(grep("H$",CerG1$LipidGroup))!=0){
    pr <- grep("H$",CerG1$LipidGroup)
  }else{pr <- grep("Na",CerG1$LipidGroup)}
  CerG1 <- CerG1[pr,]
}else{CerG1 <- NULL}
####################
if(length(grep("CerG2$",dup_lipid_pos$Class))!=0){
  CerG2 <- dup_lipid_pos[grep("CerG2$",dup_lipid_pos$Class),]
  if(length(grep("H$",CerG2$LipidGroup))!=0){
    pr <- grep("H$",CerG2$LipidGroup)
  }else if(length(grep("NH4",CerG2$LipidGroup))!=0){
    pr <- grep("NH4",CerG2$LipidGroup)
  }else{pr <- grep("Na",CerG2$LipidGroup)}
  CerG2 <- CerG2[pr,]
}else{CerG2 <- NULL}
####################
if(length(grep("CerG2GNAc1",dup_lipid_pos$Class))!=0){
  CerG2GNAc1 <- dup_lipid_pos[grep("CerG2GNAc1",dup_lipid_pos$Class),]
  if(length(grep("H$",CerG2GNAc1$LipidGroup))!=0){
    pr <- grep("H$",CerG2GNAc1$LipidGroup)
  }else if(length(grep("NH4",CerG2GNAc1$LipidGroup))!=0){
    pr <- grep("NH4",CerG2GNAc1$LipidGroup)
  }else{pr <- grep("Na",CerG2GNAc1$LipidGroup)}
  CerG2GNAc1 <- CerG2GNAc1[pr,]
}else{CerG2GNAc1 <- NULL}
####################
if(length(grep("CerG3$",dup_lipid_pos$Class))!=0){
  CerG3 <- dup_lipid_pos[grep("CerG3$",dup_lipid_pos$Class),]
  if(length(grep("H$",CerG3$LipidGroup))!=0){
    pr <- grep("H$",CerG3$LipidGroup)
  }else if(length(grep("NH4",CerG3$LipidGroup))!=0){
    pr <- grep("NH4",CerG3$LipidGroup)
  }else{pr <- grep("Na",CerG3$LipidGroup)}
  CerG3 <- CerG3[pr,]
}else{CerG3 <- NULL}
####################
if(length(grep("CerG3GNAc1",dup_lipid_pos$Class))!=0){
  CerG3GNAc1 <- dup_lipid_pos[grep("CerG3GNAc1",dup_lipid_pos$Class),]
  if(length(grep("H$",CerG3GNAc1$LipidGroup))!=0){
    pr <- grep("H$",CerG3GNAc1$LipidGroup)
  }else if(length(grep("NH4",CerG3GNAc1$LipidGroup))!=0){
    pr <- grep("NH4",CerG3GNAc1$LipidGroup)
  }else{pr <- grep("Na",CerG3GNAc1$LipidGroup)}
  CerG3GNAc1 <- CerG3GNAc1[pr,]
}else{CerG3GNAc1 <- NULL}
####################
if(length(grep("CerG3GNAc2",dup_lipid_pos$Class))!=0){
  CerG3GNAc2 <- dup_lipid_pos[grep("CerG3GNAc2",dup_lipid_pos$Class),]
  if(length(grep("H$",CerG3GNAc2$LipidGroup))!=0){
    pr <- grep("H$",CerG3GNAc2$LipidGroup)
  }else if(length(grep("NH4",CerG3GNAc2$LipidGroup))!=0){
    pr <- grep("NH4",CerG3GNAc2$LipidGroup)
  }else{pr <- grep("Na",CerG3GNAc2$LipidGroup)}
  CerG3GNAc2 <- CerG3GNAc2[pr,]
}else{CerG3GNAc2 <- NULL}
####################
if(length(grep("CerP",dup_lipid_pos$Class))!=0){
  CerP <- dup_lipid_pos[grep("CerP",dup_lipid_pos$Class),]
  if(length(grep("NH4",CerP$LipidGroup))!=0){
    pr <- grep("NH4",CerP$LipidGroup)
  }else if(length(grep("H$",CerP$LipidGroup))!=0){
    pr <- grep("H$",CerP$LipidGroup)
  }else{pr <- grep("Na",CerP$LipidGroup)}
  CerP <- CerP[pr,]
}else{CerP <- NULL}
####################
if(length(grep("ChE",dup_lipid_pos$Class))!=0){
  ChE <- dup_lipid_pos[grep("ChE",dup_lipid_pos$Class),]
  if(length(grep("NH4",ChE$LipidGroup))!=0){
    pr <- grep("NH4",ChE$LipidGroup)
  }else if(length(grep("Na",ChE$LipidGroup))!=0){
    pr <- grep("Na",ChE$LipidGroup)
  }else{pr <- grep("H$",ChE$LipidGroup)}
  ChE <- ChE[pr,]
}else{ChE <- NULL}
####################
if(length(grep("Co",dup_lipid_pos$Class))!=0){
  Co <- dup_lipid_pos[grep("Co",dup_lipid_pos$Class),]
  if(length(grep("NH4",Co$LipidGroup))!=0){
    pr <- grep("NH4",Co$LipidGroup)
  }else if(length(grep("H$",Co$LipidGroup))!=0){
    pr <- grep("H$",Co$LipidGroup)
  }else{pr <- grep("Na",Co$LipidGroup)}
  Co <- Co[pr,]
}else{Co <- NULL}
####################
if(length(grep("cPA",dup_lipid_pos$Class))!=0){
  cPA <- dup_lipid_pos[grep("cPA",dup_lipid_pos$Class),]
  if(length(grep("NH4",cPA$LipidGroup))!=0){
    pr <- grep("NH4",cPA$LipidGroup)
  }else if(length(grep("H$",cPA$LipidGroup))!=0){
    pr <- grep("H$",cPA$LipidGroup)
  }else{pr <- grep("Na",cPA$LipidGroup)}
  cPA <- cPA[pr,]
}else{cPA <- NULL}
####################
if(length(grep("^DG$",dup_lipid_pos$Class))!=0){
  DG <- dup_lipid_pos[grep("^DG$",dup_lipid_pos$Class),]
  if(length(grep("NH4",DG$LipidGroup))!=0){
    pr <- grep("NH4",DG$LipidGroup)
  }else if(length(grep("H$",DG$LipidGroup))!=0){
    pr <- grep("H$",DG$LipidGroup)
  }else{pr <- grep("Na",DG$LipidGroup)}
  DG <- DG[pr,]
}else{DG <- NULL}
####################
if(length(grep("DGMG",dup_lipid_pos$Class))!=0){
  DGMG <- dup_lipid_pos[grep("DGMG",dup_lipid_pos$Class),]
  if(length(grep("Na",DGMG$LipidGroup))!=0){
    pr <- grep("Na",DGMG$LipidGroup)
  }else if(length(grep("NH4",DGMG$LipidGroup))!=0){
    pr <- grep("NH4",DGMG$LipidGroup)
  }else{pr <- grep("H$",DGMG$LipidGroup)}
  DGMG <- DGMG[pr,]
}else{DGMG <- NULL}
####################
if(length(grep("DGDG",dup_lipid_pos$Class))!=0){
  DGDG <- dup_lipid_pos[grep("DGDG",dup_lipid_pos$Class),]
  if(length(grep("Na",DGDG$LipidGroup))!=0){
    pr <- grep("Na",DGDG$LipidGroup)
  }else if(length(grep("NH4",DGDG$LipidGroup))!=0){
    pr <- grep("NH4",DGDG$LipidGroup)
  }else{pr <- grep("H$",DGDG$LipidGroup)}
  DGDG <- DGDG[pr,]
}else{DGDG <- NULL}
####################
if(length(grep("^dMePE",dup_lipid_pos$Class))!=0){
  dMePE <- dup_lipid_pos[grep("^dMePE",dup_lipid_pos$Class),]
  if(length(grep("H$",dMePE$LipidGroup))!=0){
    pr <- grep("H$",dMePE$LipidGroup)
  }else if(length(grep("Na",dMePE$LipidGroup))!=0){
    pr <- grep("Na",dMePE$LipidGroup)
  }else{pr <- grep("NH4",dMePE$LipidGroup)}
  dMePE <- dMePE[pr,]
}else{dMePE <- NULL}
####################
if(length(grep("GD1a",dup_lipid_pos$Class))!=0){
  GD1a <- dup_lipid_pos[grep("GD1a",dup_lipid_pos$Class),]
  if(length(grep("NH4",GD1a$LipidGroup))!=0){
    pr <- grep("NH4",GD1a$LipidGroup)
  }else if(length(grep("Na",GD1a$LipidGroup))!=0){
    pr <- grep("Na",GD1a$LipidGroup)
  }else{pr <- grep("H$",GD1a$LipidGroup)}
  GD1a <- GD1a[pr,]
}else{GD1a <- NULL}
####################
if(length(grep("GD1b",dup_lipid_pos$Class))!=0){
  GD1b <- dup_lipid_pos[grep("GD1b",dup_lipid_pos$Class),]
  if(length(grep("NH4",GD1b$LipidGroup))!=0){
    pr <- grep("NH4",GD1b$LipidGroup)
  }else if(length(grep("Na",GD1b$LipidGroup))!=0){
    pr <- grep("Na",GD1b$LipidGroup)
  }else{pr <- grep("H$",GD1b$LipidGroup)}
  GD1b <- GD1b[pr,]
}else{GD1b <- NULL}
####################
if(length(grep("GD2",dup_lipid_pos$Class))!=0){
  GD2 <- dup_lipid_pos[grep("GD2",dup_lipid_pos$Class),]
  if(length(grep("NH4",GD2$LipidGroup))!=0){
    pr <- grep("NH4",GD2$LipidGroup)
  }else if(length(grep("Na",GD2$LipidGroup))!=0){
    pr <- grep("Na",GD2$LipidGroup)
  }else{pr <- grep("H$",GD2$LipidGroup)}
  GD2 <- GD2[pr,]
}else{GD2 <- NULL}
####################
if(length(grep("GD3",dup_lipid_pos$Class))!=0){
  GD3 <- dup_lipid_pos[grep("GD3",dup_lipid_pos$Class),]
  if(length(grep("NH4",GD3$LipidGroup))!=0){
    pr <- grep("NH4",GD3$LipidGroup)
  }else if(length(grep("Na",GD3$LipidGroup))!=0){
    pr <- grep("Na",GD3$LipidGroup)
  }else{pr <- grep("H$",GD3$LipidGroup)}
  GD3 <- GD3[pr,]
}else{GD3 <- NULL}
####################
if(length(grep("GM1",dup_lipid_pos$Class))!=0){
  GM1 <- dup_lipid_pos[grep("GM1",dup_lipid_pos$Class),]
  if(length(grep("NH4",GM1$LipidGroup))!=0){
    pr <- grep("NH4",GM1$LipidGroup)
  }else if(length(grep("Na",GM1$LipidGroup))!=0){
    pr <- grep("Na",GM1$LipidGroup)
  }else{pr <- grep("H$",GM1$LipidGroup)}
  GM1 <- GM1[pr,]
}else{GM1 <- NULL}
####################
if(length(grep("GM2",dup_lipid_pos$Class))!=0){
  GM2 <- dup_lipid_pos[grep("GM2",dup_lipid_pos$Class),]
  if(length(grep("NH4",GM2$LipidGroup))!=0){
    pr <- grep("NH4",GM2$LipidGroup)
  }else if(length(grep("Na",GM2$LipidGroup))!=0){
    pr <- grep("Na",GM2$LipidGroup)
  }else{pr <- grep("H$",GM2$LipidGroup)}
  GM2 <- GM2[pr,]
}else{GM2 <- NULL}
####################
if(length(grep("GM3",dup_lipid_pos$Class))!=0){
  GM3 <- dup_lipid_pos[grep("GM3",dup_lipid_pos$Class),]
  if(length(grep("NH4",GM3$LipidGroup))!=0){
    pr <- grep("NH4",GM3$LipidGroup)
  }else if(length(grep("Na",GM3$LipidGroup))!=0){
    pr <- grep("Na",GM3$LipidGroup)
  }else{pr <- grep("H$",GM3$LipidGroup)}
  GM3 <- GM3[pr,]
}else{GM3 <- NULL}
####################
if(length(grep("GQ1b",dup_lipid_pos$Class))!=0){
  GQ1b <- dup_lipid_pos[grep("GQ1b",dup_lipid_pos$Class),]
  if(length(grep("NH4",GQ1b$LipidGroup))!=0){
    pr <- grep("NH4",GQ1b$LipidGroup)
  }else if(length(grep("Na",GQ1b$LipidGroup))!=0){
    pr <- grep("Na",GQ1b$LipidGroup)
  }else{pr <- grep("H$",GQ1b$LipidGroup)}
  GQ1b <- GQ1b[pr,]
}else{GQ1b <- NULL}
####################
if(length(grep("GQ1c",dup_lipid_pos$Class))!=0){
  GQ1c <- dup_lipid_pos[grep("GQ1c",dup_lipid_pos$Class),]
  if(length(grep("NH4",GQ1c$LipidGroup))!=0){
    pr <- grep("NH4",GQ1c$LipidGroup)
  }else if(length(grep("Na",GQ1c$LipidGroup))!=0){
    pr <- grep("Na",GQ1c$LipidGroup)
  }else{pr <- grep("H$",GQ1c$LipidGroup)}
  GQ1c <- GQ1c[pr,]
}else{GQ1c <- NULL}
####################
if(length(grep("GT1a",dup_lipid_pos$Class))!=0){
  GT1a <- dup_lipid_pos[grep("GT1a",dup_lipid_pos$Class),]
  if(length(grep("NH4",GT1a$LipidGroup))!=0){
    pr <- grep("NH4",GT1a$LipidGroup)
  }else if(length(grep("Na",GT1a$LipidGroup))!=0){
    pr <- grep("Na",GT1a$LipidGroup)
  }else{pr <- grep("H$",GT1a$LipidGroup)}
  GT1a <- GT1a[pr,]
}else{GT1a <- NULL}
####################
if(length(grep("GT1b",dup_lipid_pos$Class))!=0){
  GT1b <- dup_lipid_pos[grep("GT1b",dup_lipid_pos$Class),]
  if(length(grep("NH4",GT1b$LipidGroup))!=0){
    pr <- grep("NH4",GT1b$LipidGroup)
  }else if(length(grep("Na",GT1b$LipidGroup))!=0){
    pr <- grep("Na",GT1b$LipidGroup)
  }else{pr <- grep("H$",GT1b$LipidGroup)}
  GT1b <- GT1b[pr,]
}else{GT1b <- NULL}
####################
if(length(grep("GT1c",dup_lipid_pos$Class))!=0){
  GT1c <- dup_lipid_pos[grep("GT1c",dup_lipid_pos$Class),]
  if(length(grep("NH4",GT1c$LipidGroup))!=0){
    pr <- grep("NH4",GT1c$LipidGroup)
  }else if(length(grep("Na",GT1c$LipidGroup))!=0){
    pr <- grep("Na",GT1c$LipidGroup)
  }else{pr <- grep("H$",GT1c$LipidGroup)}
  GT1c <- GT1c[pr,]
}else{GT1c <- NULL}
####################
if(length(grep("GT2",dup_lipid_pos$Class))!=0){
  GT2 <- dup_lipid_pos[grep("GT2",dup_lipid_pos$Class),]
  if(length(grep("NH4",GT2$LipidGroup))!=0){
    pr <- grep("NH4",GT2$LipidGroup)
  }else if(length(grep("Na",GT2$LipidGroup))!=0){
    pr <- grep("Na",GT2$LipidGroup)
  }else{pr <- grep("H$",GT2$LipidGroup)}
  GT2 <- GT2[pr,]
}else{GT2 <- NULL}
####################
if(length(grep("GT3",dup_lipid_pos$Class))!=0){
  GT3 <- dup_lipid_pos[grep("GT3",dup_lipid_pos$Class),]
  if(length(grep("NH4",GT3$LipidGroup))!=0){
    pr <- grep("NH4",GT3$LipidGroup)
  }else if(length(grep("Na",GT3$LipidGroup))!=0){
    pr <- grep("Na",GT3$LipidGroup)
  }else{pr <- grep("H$",GT3$LipidGroup)}
  GT3 <- GT3[pr,]
}else{GT3 <- NULL}
####################
if(length(grep("LdMePE",dup_lipid_pos$Class))!=0){
  LdMePE <- dup_lipid_pos[grep("LdMePE",dup_lipid_pos$Class),]
  if(length(grep("H$",LdMePE$LipidGroup))!=0){
    pr <- grep("H$",LdMePE$LipidGroup)
  }else if(length(grep("Na",LdMePE$LipidGroup))!=0){
    pr <- grep("Na",LdMePE$LipidGroup)
  }else{pr <- grep("NH4",LdMePE$LipidGroup)}
  LdMePE <- LdMePE[pr,]
}else{LdMePE <- NULL}
####################
if(length(grep("LPA",dup_lipid_pos$Class))!=0){
  LPA <- dup_lipid_pos[grep("LPA",dup_lipid_pos$Class),]
  if(length(grep("NH4",LPA$LipidGroup))!=0){
    pr <- grep("NH4",LPA$LipidGroup)
  }else if(length(grep("H$",LPA$LipidGroup))!=0){
    pr <- grep("H$",LPA$LipidGroup)
  }else{pr <- grep("Na",LPA$LipidGroup)}
  LPA <- LPA[pr,]
}else{LPA <- NULL}
####################
if(length(grep("LPC",dup_lipid_pos$Class))!=0){
  LPC <- dup_lipid_pos[grep("LPC",dup_lipid_pos$Class),]
  if(length(grep("H$",LPC$LipidGroup))!=0){
    pr <- grep("H$",LPC$LipidGroup)
  }else if(length(grep("Na",LPC$LipidGroup))!=0){
    pr <- grep("Na",LPC$LipidGroup)
  }else{pr <- grep("NH4",LPC$LipidGroup)}
  LPC <- LPC[pr,]
}else{LPC <- NULL}
####################
if(length(grep("LPE$",dup_lipid_pos$Class))!=0){
  LPE <- dup_lipid_pos[grep("LPE$",dup_lipid_pos$Class),]
  if(length(grep("H$",LPE$LipidGroup))!=0){
    pr <- grep("H$",LPE$LipidGroup)
  }else if(length(grep("Na",LPE$LipidGroup))!=0){
    pr <- grep("Na",LPE$LipidGroup)
  }else{pr <- grep("NH4",LPE$LipidGroup)}
  LPE <- LPE[pr,]
}else{LPE <- NULL}
####################
if(length(grep("LPEt",dup_lipid_pos$Class))!=0){
  LPEt <- dup_lipid_pos[grep("LPEt",dup_lipid_pos$Class),]
  if(length(grep("H$",LPEt$LipidGroup))!=0){
    pr <- grep("H$",LPEt$LipidGroup)
  }else if(length(grep("Na",LPEt$LipidGroup))!=0){
    pr <- grep("Na",LPEt$LipidGroup)
  }else{pr <- grep("NH4",LPEt$LipidGroup)}
  LPEt <- LPEt[pr,]
}else{LPEt <- NULL}
####################
if(length(grep("LPG",dup_lipid_pos$Class))!=0){
  LPG <- dup_lipid_pos[grep("LPG",dup_lipid_pos$Class),]
  if(length(grep("NH4",LPG$LipidGroup))!=0){
    pr <- grep("NH4",LPG$LipidGroup)
  }else if(length(grep("H$",LPG$LipidGroup))!=0){
    pr <- grep("H$",LPG$LipidGroup)
  }else{pr <- grep("Na",LPG$LipidGroup)}
  LPG <- LPG[pr,]
}else{LPG <- NULL}
####################
if(length(grep("LPI",dup_lipid_pos$Class))!=0){
  LPI <- dup_lipid_pos[grep("LPI",dup_lipid_pos$Class),]
  if(length(grep("H$",LPI$LipidGroup))!=0){
    pr <- grep("H$",LPI$LipidGroup)
  }else if(length(grep("NH4",LPI$LipidGroup))!=0){
    pr <- grep("NH4",LPI$LipidGroup)
  }else{pr <- grep("Na",LPI$LipidGroup)}
  LPI <- LPI[pr,]
}else{LPI <- NULL}
####################
if(length(grep("LPMe",dup_lipid_pos$Class))!=0){
  LPMe <- dup_lipid_pos[grep("LPMe",dup_lipid_pos$Class),]
  if(length(grep("NH4",LPMe$LipidGroup))!=0){
    pr <- grep("NH4",LPMe$LipidGroup)
  }else if(length(grep("H$",LPMe$LipidGroup))!=0){
    pr <- grep("H$",LPMe$LipidGroup)
  }else{pr <- grep("Na",LPMe$LipidGroup)}
  LPMe <- LPMe[pr,]
}else{LPMe <- NULL}
####################
if(length(grep("LPS",dup_lipid_pos$Class))!=0){
  LPS <- dup_lipid_pos[grep("LPS",dup_lipid_pos$Class),]
  if(length(grep("H$",LPS$LipidGroup))!=0){
    pr <- grep("H$",LPS$LipidGroup)
  }else if(length(grep("Na",LPS$LipidGroup))!=0){
    pr <- grep("Na",LPS$LipidGroup)
  }else{pr <- grep("NH4",LPS$LipidGroup)}
  LPS <- LPS[pr,]
}else{LPS <- NULL}
####################
if(length(grep("LSM",dup_lipid_pos$Class))!=0){
  LSM <- dup_lipid_pos[grep("LSM",dup_lipid_pos$Class),]
  if(length(grep("H$",LSM$LipidGroup))!=0){
    pr <- grep("H$",LSM$LipidGroup)
  }else if(length(grep("Na",LSM$LipidGroup))!=0){
    pr <- grep("Na",LSM$LipidGroup)
  }else{pr <- grep("NH4",LSM$LipidGroup)}
  LSM <- LSM[pr,]
}else{LSM <- NULL}
####################
if(length(grep("^MG$",dup_lipid_pos$Class))!=0){
  MG <- dup_lipid_pos[grep("^MG$",dup_lipid_pos$Class),]
  if(length(grep("NH4",MG$LipidGroup))!=0){
    pr <- grep("NH4",MG$LipidGroup)
  }else if(length(grep("H$",MG$LipidGroup))!=0){
    pr <- grep("H$",MG$LipidGroup)
  }else{pr <- grep("Na",MG$LipidGroup)}
  MG <- MG[pr,]
}else{MG <- NULL}
####################
if(length(grep("MGDG",dup_lipid_pos$Class))!=0){
  MGDG <- dup_lipid_pos[grep("MGDG",dup_lipid_pos$Class),]
  if(length(grep("Na",MGDG$LipidGroup))!=0){
    pr <- grep("Na",MGDG$LipidGroup)
  }else if(length(grep("NH4",MGDG$LipidGroup))!=0){
    pr <- grep("NH4",MGDG$LipidGroup)
  }else{pr <- grep("H$",MGDG$LipidGroup)}
  MGDG <- MGDG[pr,]
}else{MGDG <- NULL}
####################
if(length(grep("MGMG",dup_lipid_pos$Class))!=0){
  MGMG <- dup_lipid_pos[grep("MGMG",dup_lipid_pos$Class),]
  if(length(grep("Na",MGMG$LipidGroup))!=0){
    pr <- grep("Na",MGMG$LipidGroup)
  }else if(length(grep("NH4",MGMG$LipidGroup))!=0){
    pr <- grep("NH4",MGMG$LipidGroup)
  }else{pr <- grep("H$",MGMG$LipidGroup)}
  MGMG <- MGMG[pr,]
}else{MGMG <- NULL}
####################
if(length(grep("OAHFA",dup_lipid_pos$Class))!=0){
  OAHFA <- dup_lipid_pos[grep("OAHFA",dup_lipid_pos$Class),]
  if(length(grep("H$",OAHFA$LipidGroup))!=0){
    pr <- grep("H$",OAHFA$LipidGroup)
  }else if(length(grep("Na",OAHFA$LipidGroup))!=0){
    pr <- grep("Na",OAHFA$LipidGroup)
  }else{pr <- grep("NH4",OAHFA$LipidGroup)}
  OAHFA <- OAHFA[pr,]
}else{OAHFA <- NULL}
####################
if(length(grep("^PA$",dup_lipid_pos$Class))!=0){
  PA <- dup_lipid_pos[grep("^PA$",dup_lipid_pos$Class),]
  if(length(grep("NH4",PA$LipidGroup))!=0){
    pr <- grep("NH4",PA$LipidGroup)
  }else if(length(grep("H$",PA$LipidGroup))!=0){
    pr <- grep("H$",PA$LipidGroup)
  }else{pr <- grep("Na",PA$LipidGroup)}
  PA <- PA[pr,]
}else{PA <- NULL}
####################
if(length(grep("PAF",dup_lipid_pos$Class))!=0){
  PAF <- dup_lipid_pos[grep("PAF",dup_lipid_pos$Class),]
  if(length(grep("H$",PAF$LipidGroup))!=0){
    pr <- grep("H$",PAF$LipidGroup)
  }else if(length(grep("Na",PAF$LipidGroup))!=0){
    pr <- grep("Na",PAF$LipidGroup)
  }else{pr <- grep("NH4",PAF$LipidGroup)}
  PAF <- PAF[pr,]
}else{PAF <- NULL}
####################
if(length(grep("^PC$",dup_lipid_pos$Class))!=0){
  PC <- dup_lipid_pos[grep("^PC$",dup_lipid_pos$Class),]
  if(length(grep("H$",PC$LipidGroup))!=0){
    pr <- grep("H$",PC$LipidGroup)
  }else if(length(grep("Na",PC$LipidGroup))!=0){
    pr <- grep("Na",PC$LipidGroup)
  }else{pr <- grep("NH4",PC$LipidGroup)}
  PC <- PC[pr,]
}else{PC <- NULL}
####################
if(length(grep("^PE$",dup_lipid_pos$Class))!=0){
  PE <- dup_lipid_pos[grep("^PE$",dup_lipid_pos$Class),]
  if(length(grep("H$",PE$LipidGroup))!=0){
    pr <- grep("H$",PE$LipidGroup)
  }else if(length(grep("Na",PE$LipidGroup))!=0){
    pr <- grep("Na",PE$LipidGroup)
  }else{pr <- grep("NH4",PE$LipidGroup)}
  PE <- PE[pr,]
}else{PE <- NULL}
####################
if(length(grep("^PEt",dup_lipid_pos$Class))!=0){
  PEt <- dup_lipid_pos[grep("^PEt",dup_lipid_pos$Class),]
  if(length(grep("H$",PEt$LipidGroup))!=0){
    pr <- grep("H$",PEt$LipidGroup)
  }else if(length(grep("Na",PEt$LipidGroup))!=0){
    pr <- grep("Na",PEt$LipidGroup)
  }else{pr <- grep("NH4",PEt$LipidGroup)}
  PEt <- PEt[pr,]
}else{PEt <- NULL}
####################
if(length(grep("^PG$",dup_lipid_pos$Class))!=0){
  PG <- dup_lipid_pos[grep("^PG$",dup_lipid_pos$Class),]
  if(length(grep("NH4",PG$LipidGroup))!=0){
    pr <- grep("NH4",PG$LipidGroup)
  }else if(length(grep("H$",PG$LipidGroup))!=0){
    pr <- grep("H$",PG$LipidGroup)
  }else{pr <- grep("Na",PG$LipidGroup)}
  PG <- PG[pr,]
}else{PG <- NULL}
####################
if(length(grep("phSM",dup_lipid_pos$Class))!=0){
  phSM <- dup_lipid_pos[grep("phSM",dup_lipid_pos$Class),]
  if(length(grep("H$",phSM$LipidGroup))!=0){
    pr <- grep("H$",phSM$LipidGroup)
  }else{pr <- grep("Na",phSM$LipidGroup)}
  phSM <- phSM[pr,]
}else{phSM <- NULL}
####################
if(length(grep("^PI$",dup_lipid_pos$Class))!=0){
  PI <- dup_lipid_pos[grep("^PI$",dup_lipid_pos$Class),]
  if(length(grep("H$",PI$LipidGroup))!=0){
    pr <- grep("H$",PI$LipidGroup)
  }else if(length(grep("NH4",PI$LipidGroup))!=0){
    pr <- grep("NH4",PI$LipidGroup)
  }else{pr <- grep("Na",PI$LipidGroup)}
  PI <- PI[pr,]
}else{PI <- NULL}
####################
if(length(grep("PIP$",dup_lipid_pos$Class))!=0){
  PIP <- dup_lipid_pos[grep("PIP$",dup_lipid_pos$Class),]
  if(length(grep("H$",PIP$LipidGroup))!=0){
    pr <- grep("H$",PIP$LipidGroup)
  }else if(length(grep("NH4",PIP$LipidGroup))!=0){
    pr <- grep("NH4",PIP$LipidGroup)
  }else{pr <- grep("Na",PIP$LipidGroup)}
  PIP <- PIP[pr,]
}else{PIP <- NULL}
####################
if(length(grep("PIP2",dup_lipid_pos$Class))!=0){
  PIP2 <- dup_lipid_pos[grep("PIP2",dup_lipid_pos$Class),]
  if(length(grep("H$",PIP2$LipidGroup))!=0){
    pr <- grep("H$",PIP2$LipidGroup)
  }else if(length(grep("NH4",PIP2$LipidGroup))!=0){
    pr <- grep("NH4",PIP2$LipidGroup)
  }else{pr <- grep("Na",PIP2$LipidGroup)}
  PIP2 <- PIP2[pr,]
}else{PIP2 <- NULL}
####################
if(length(grep("PIP3",dup_lipid_pos$Class))!=0){
  PIP3 <- dup_lipid_pos[grep("PIP3",dup_lipid_pos$Class),]
  if(length(grep("H$",PIP3$LipidGroup))!=0){
    pr <- grep("H$",PIP3$LipidGroup)
  }else if(length(grep("NH4",PIP3$LipidGroup))!=0){
    pr <- grep("NH4",PIP3$LipidGroup)
  }else{pr <- grep("Na",PIP3$LipidGroup)}
  PIP3 <- PIP3[pr,]
}else{PIP3 <- NULL}
####################
if(length(grep("^PMe",dup_lipid_pos$Class))!=0){
  PMe <- dup_lipid_pos[grep("^PMe",dup_lipid_pos$Class),]
  if(length(grep("NH4",PMe$LipidGroup))!=0){
    pr <- grep("NH4",PMe$LipidGroup)
  }else if(length(grep("H$",PMe$LipidGroup))!=0){
    pr <- grep("H$",PMe$LipidGroup)
  }else{pr <- grep("Na",PMe$LipidGroup)}
  PMe <- PMe[pr,]
}else{PMe <- NULL}
####################
if(length(grep("^PS$",dup_lipid_pos$Class))!=0){
  PS <- dup_lipid_pos[grep("^PS$",dup_lipid_pos$Class),]
  if(length(grep("H$",PS$LipidGroup))!=0){
    pr <- grep("H$",PS$LipidGroup)
  }else if(length(grep("Na",PS$LipidGroup))!=0){
    pr <- grep("Na",PS$LipidGroup)
  }else{pr <- grep("NH4",PS$LipidGroup)}
  PS <- PS[pr,]
}else{PS <- NULL}
####################
if(length(grep("^SiE",dup_lipid_pos$Class))!=0){
  SiE <- dup_lipid_pos[grep("^SiE",dup_lipid_pos$Class),]
  if(length(grep("NH4",SiE$LipidGroup))!=0){
    pr <- grep("NH4",SiE$LipidGroup)
  }else if(length(grep("Na",SiE$LipidGroup))!=0){
    pr <- grep("Na",SiE$LipidGroup)
  }else{pr <- grep("H$",SiE$LipidGroup)}
  SiE <- SiE[pr,]
}else{SiE <- NULL}
####################
if(length(grep("^SM",dup_lipid_pos$Class))!=0){
  SM <- dup_lipid_pos[grep("^SM",dup_lipid_pos$Class),]
  if(length(grep("H$",SM$LipidGroup))!=0){
    pr <- grep("H$",SM$LipidGroup)
  }else if(length(grep("Na",SM$LipidGroup))!=0){
    pr <- grep("Na",SM$LipidGroup)
  }else{pr <- grep("NH4",SM$LipidGroup)}
  SM <- SM[pr,]
}else{SM <- NULL}
####################
if(length(grep("So$",dup_lipid_pos$Class))!=0){
  So <- dup_lipid_pos[grep("So$",dup_lipid_pos$Class),]
  if(length(grep("H$",So$LipidGroup))!=0){
    pr <- grep("H$",So$LipidGroup)
  }else if(length(grep("NH4",So$LipidGroup))!=0){
    pr <- grep("NH4",So$LipidGroup)
  }else{pr <- grep("Na",So$LipidGroup)}
  So <- So[pr,]
}else{So <- NULL}
####################
if(length(grep("SoG1",dup_lipid_pos$Class))!=0){
  SoG1 <- dup_lipid_pos[grep("SoG1",dup_lipid_pos$Class),]
  if(length(grep("H$",SoG1$LipidGroup))!=0){
    pr <- grep("H$",SoG1$LipidGroup)
  }else if(length(grep("NH4",SoG1$LipidGroup))!=0){
    pr <- grep("NH4",SoG1$LipidGroup)
  }else{pr <- grep("Na",SoG1$LipidGroup)}
  SoG1 <- SoG1[pr,]
}else{SoG1 <- NULL}
####################
if(length(grep("SoP",dup_lipid_pos$Class))!=0){
  SoP <- dup_lipid_pos[grep("SoP",dup_lipid_pos$Class),]
  if(length(grep("H$",SoP$LipidGroup))!=0){
    pr <- grep("H$",SoP$LipidGroup)
  }else if(length(grep("NH4",SoP$LipidGroup))!=0){
    pr <- grep("NH4",SoP$LipidGroup)
  }else{pr <- grep("Na",SoP$LipidGroup)}
  SoP <- SoP[pr,]
}else{SoP <- NULL}
####################
if(length(grep("SQMG",dup_lipid_pos$Class))!=0){
  SQMG <- dup_lipid_pos[grep("SQMG",dup_lipid_pos$Class),]
  if(length(grep("Na",SQMG$LipidGroup))!=0){
    pr <- grep("Na",SQMG$LipidGroup)
  }else if(length(grep("NH4",SQMG$LipidGroup))!=0){
    pr <- grep("NH4",SQMG$LipidGroup)
  }else{pr <- grep("H$",SQMG$LipidGroup)}
  SQMG <- SQMG[pr,]
}else{SQMG <- NULL}
####################
if(length(grep("ST",dup_lipid_pos$Class))!=0){
  ST <- dup_lipid_pos[grep("ST",dup_lipid_pos$Class),]
  if(length(grep("H$",ST$LipidGroup))!=0){
    pr <- grep("H$",ST$LipidGroup)
  }else if(length(grep("Na",ST$LipidGroup))!=0){
    pr <- grep("Na",ST$LipidGroup)
  }else{pr <- grep("NH4",ST$LipidGroup)}
  ST <- ST[pr,]
}else{ST <- NULL}
####################
if(length(grep("StE",dup_lipid_pos$Class))!=0){
  StE <- dup_lipid_pos[grep("StE",dup_lipid_pos$Class),]
  if(length(grep("NH4",StE$LipidGroup))!=0){
    pr <- grep("NH4",StE$LipidGroup)
  }else if(length(grep("Na",StE$LipidGroup))!=0){
    pr <- grep("Na",StE$LipidGroup)
  }else{pr <- grep("H$",StE$LipidGroup)}
  StE <- StE[pr,]
}else{StE <- NULL}
####################
if(length(grep("TG",dup_lipid_pos$Class))!=0){
  TG <- dup_lipid_pos[grep("TG",dup_lipid_pos$Class),]
  if(length(grep("NH4",TG$LipidGroup))!=0){
    pr <- grep("NH4",TG$LipidGroup)
  }else if(length(grep("H$",TG$LipidGroup))!=0){
    pr <- grep("H$",TG$LipidGroup)
  }else{pr <- grep("Na",TG$LipidGroup)}
  TG <- TG[pr,]
}else{TG <- NULL}
####################
if(length(grep("WE",dup_lipid_pos$Class))!=0){
  WE <- dup_lipid_pos[grep("WE",dup_lipid_pos$Class),]
  if(length(grep("NH4",WE$LipidGroup))!=0){
    pr <- grep("NH4",WE$LipidGroup)
  }else{
    pr <- grep("H$",WE$LipidGroup)
  }
}else{WE <- NULL}
####################
if(length(grep("ZyE",dup_lipid_pos$Class))!=0){
  ZyE <- dup_lipid_pos[grep("ZyE",dup_lipid_pos$Class),]
  if(length(grep("NH4",ZyE$LipidGroup))!=0){
    pr <- grep("NH4",ZyE$LipidGroup)
  }else if(length(grep("Na",ZyE$LipidGroup))!=0){
    pr <- grep("Na",ZyE$LipidGroup)
  }else{pr <- grep("H$",ZyE$LipidGroup)}
  ZyE <- ZyE[pr,]
}else{ZyE <- NULL}

prior_adduct_pos <- rbind(AcCa ,      AGlcSiE  ,  Cer    ,    CerG1   ,  
                          CerG2 ,     CerG2GNAc1, CerG3   ,   CerG3GNAc1,
                          CerG3GNAc2, CerP ,      ChE   ,         
                          Co ,        cPA   ,     DG  ,       DGDG  ,    
                          DGMG ,      dMePE  ,    GD1a    ,   GD1b  ,    
                          GD2 ,       GD3    ,    GM1    ,    GM2    ,   
                          GM3 ,       GQ1b   ,    GQ1c    ,   GT1a  ,    
                          GT1b   ,    GT1c  ,     GT2    ,    GT3   ,    
                          LdMePE ,    LPA   ,     LPC  ,      LPE    ,   
                          LPEt ,      LPG    ,    LPI   ,     LPMe     , 
                          LPS   ,     LSM    ,    MG    ,     MGDG    ,  
                          MGMG  ,     OAHFA   ,   PA     ,    PAF     ,  
                          PC ,        PE  ,       PEt ,       PG     ,   
                          phSM  ,     PI     ,    PIP  ,      PIP2    ,  
                          PIP3 ,      PMe   ,     PS     ,    SiE     ,  
                          SM   ,      So     ,    SoG1   ,    SoP  ,     
                          SQMG    ,   ST   ,      StE      , 
                          TG   ,      WE     ,    ZyE)

#############################################
rm(Cer    ,    CerG1   ,  
   CerG2 ,     CerG2GNAc1, CerG3   ,   CerG3GNAc1,
   CerG3GNAc2, CerP ,           
   cPA   ,     DGDG  ,    
   DGMG ,      dMePE  ,    GD1a    ,   GD1b  ,    
   GD2 ,       GD3    ,    GM1    ,    GM2    ,   
   GM3 ,       GQ1b   ,    GQ1c    ,   GT1a  ,    
   GT1b   ,    GT1c  ,     GT2    ,    GT3   ,    
   LdMePE ,    LPA   ,     LPC  ,      LPE    ,   
   LPEt ,      LPG    ,    LPI   ,     LPMe     , 
   LPS   ,     LSM    ,    MGDG    ,  
   MGMG  ,     OAHFA   ,   PA     ,    PAF     ,  
   PC ,        PE  ,       PEt ,       PG     ,   
   phSM  ,     PI     ,    PIP  ,      PIP2    ,  
   PIP3 ,      PMe   ,     PS     ,     
   SM   ,      SoP  ,     
   SQMG    ,   ST)
####################
if(length(grep("^Cer$",dup_lipid_neg$Class))!=0){
  Cer <- dup_lipid_neg[grep("^Cer$",dup_lipid_neg$Class),]
  if(length(grep("HCOO",Cer$LipidGroup))!=0){
    pr <- grep("HCOO",Cer$LipidGroup)
  }else{pr <- grep("H$",Cer$LipidGroup)}
  Cer <- Cer[pr,]
}else{Cer <- NULL}
####################
if(length(grep("^CerG1$",dup_lipid_neg$Class))!=0){
  CerG1 <- dup_lipid_neg[grep("^CerG1$",dup_lipid_neg$Class),]
  if(length(grep("H$",CerG1$LipidGroup))!=0){
    pr <- grep("H$",CerG1$LipidGroup)
  }else{pr <- grep("HCOO",CerG1$LipidGroup)}
  CerG1 <- CerG1[pr,]
}else{CerG1 <- NULL}
####################
if(length(grep("CerG2$",dup_lipid_neg$Class))!=0){
  CerG2 <- dup_lipid_neg[grep("CerG2$",dup_lipid_neg$Class),]
  if(length(grep("H$",CerG2$LipidGroup))!=0){
    pr <- grep("H$",CerG2$LipidGroup)
  }else{pr <- grep("HCOO",CerG2$LipidGroup)}
  CerG2 <- CerG2[pr,]
}else{CerG2 <- NULL}
####################
if(length(grep("CerG2GNAc1",dup_lipid_neg$Class))!=0){
  CerG2GNAc1 <- dup_lipid_neg[grep("CerG2GNAc1",dup_lipid_neg$Class),]
  if(length(grep("H$",CerG2GNAc1$LipidGroup))!=0){
    pr <- grep("H$",CerG2GNAc1$LipidGroup)
  }else{pr <- grep("HCOO",CerG2GNAc1$LipidGroup)}
  CerG2GNAc1 <- CerG2GNAc1[pr,]
}else{CerG2GNAc1 <- NULL}
####################
if(length(grep("CerG3$",dup_lipid_neg$Class))!=0){
  CerG3 <- dup_lipid_neg[grep("CerG3$",dup_lipid_neg$Class),]
  if(length(grep("H$",CerG3$LipidGroup))!=0){
    pr <- grep("H$",CerG3$LipidGroup)
  }else{pr <- grep("HCOO",CerG3$LipidGroup)}
  CerG3 <- CerG3[pr,]
}else{CerG3 <- NULL}
####################
if(length(grep("CerG3GNAc1",dup_lipid_neg$Class))!=0){
  CerG3GNAc1 <- dup_lipid_neg[grep("CerG3GNAc1",dup_lipid_neg$Class),]
  if(length(grep("H$",CerG3GNAc1$LipidGroup))!=0){
    pr <- grep("H$",CerG3GNAc1$LipidGroup)
  }else{pr <- grep("HCOO",CerG3GNAc1$LipidGroup)}
  CerG3GNAc1 <- CerG3GNAc1[pr,]
}else{CerG3GNAc1 <- NULL}
####################
if(length(grep("CerG3GNAc2",dup_lipid_neg$Class))!=0){
  CerG3GNAc2 <- dup_lipid_neg[grep("CerG3GNAc2",dup_lipid_neg$Class),]
  if(length(grep("H$",CerG3GNAc2$LipidGroup))!=0){
    pr <- grep("H$",CerG3GNAc2$LipidGroup)
  }else{pr <- grep("HCOO",CerG3GNAc2$LipidGroup)}
  CerG3GNAc2 <- CerG3GNAc2[pr,]
}else{CerG3GNAc2 <- NULL}
####################
if(length(grep("CerP",dup_lipid_neg$Class))!=0){
  CerP <- dup_lipid_neg[grep("CerP",dup_lipid_neg$Class),]
  if(length(grep("H$",CerP$LipidGroup))!=0){
    pr <- grep("H$",CerP$LipidGroup)
  }else{pr <- grep("HCOO",CerP$LipidGroup)}
  CerP <- CerP[pr,]
}else{CerP <- NULL}
####################
if(length(grep("cPA",dup_lipid_neg$Class))!=0){
  cPA <- dup_lipid_neg[grep("cPA",dup_lipid_neg$Class),]
  if(length(grep("H$",cPA$LipidGroup))!=0){
    pr <- grep("H$",cPA$LipidGroup)
  }else{pr <- grep("HCOO",cPA$LipidGroup)}
  cPA <- cPA[pr,]
}else{cPA <- NULL}
####################
if(length(grep("DGMG",dup_lipid_neg$Class))!=0){
  DGMG <- dup_lipid_neg[grep("DGMG",dup_lipid_neg$Class),]
  if(length(grep("HCOO",DGMG$LipidGroup))!=0){
    pr <- grep("HCOO",DGMG$LipidGroup)
  }else{pr <- grep("H$",DGMG$LipidGroup)}
  DGMG <- DGMG[pr,]
}else{DGMG <- NULL}
####################
if(length(grep("DGDG",dup_lipid_neg$Class))!=0){
  DGDG <- dup_lipid_neg[grep("DGDG",dup_lipid_neg$Class),]
  if(length(grep("HCOO",DGDG$LipidGroup))!=0){
    pr <- grep("HCOO",DGDG$LipidGroup)
  }else{pr <- grep("H$",DGDG$LipidGroup)}
  DGDG <- DGDG[pr,]
}else{DGDG <- NULL}
####################
if(length(grep("^dMePE",dup_lipid_neg$Class))!=0){
  dMePE <- dup_lipid_neg[grep("^dMePE",dup_lipid_neg$Class),]
  if(length(grep("H$",dMePE$LipidGroup))!=0){
    pr <- grep("H$",dMePE$LipidGroup)
  }else{pr <- grep("HCOO",dMePE$LipidGroup)}
  dMePE <- dMePE[pr,]
}else{dMePE <- NULL}
####################
if(length(grep("GD1a",dup_lipid_neg$Class))!=0){
  GD1a <- dup_lipid_neg[grep("GD1a",dup_lipid_neg$Class),]
  if(length(grep("H$",GD1a$LipidGroup))!=0){
    pr <- grep("H$",GD1a$LipidGroup)
  }else{pr <- grep("HCOO",GD1a$LipidGroup)}
  GD1a <- GD1a[pr,]
}else{GD1a <- NULL}
####################
if(length(grep("GD1b",dup_lipid_neg$Class))!=0){
  GD1b <- dup_lipid_neg[grep("GD1b",dup_lipid_neg$Class),]
  if(length(grep("H$",GD1b$LipidGroup))!=0){
    pr <- grep("H$",GD1b$LipidGroup)
  }else{pr <- grep("HCOO",GD1b$LipidGroup)}
  GD1b <- GD1b[pr,]
}else{GD1b <- NULL}
####################
if(length(grep("GD2",dup_lipid_neg$Class))!=0){
  GD2 <- dup_lipid_neg[grep("GD2",dup_lipid_neg$Class),]
  if(length(grep("H$",GD2$LipidGroup))!=0){
    pr <- grep("H$",GD2$LipidGroup)
  }else{pr <- grep("HCOO",GD2$LipidGroup)}
  GD2 <- GD2[pr,]
}else{GD2 <- NULL}
####################
if(length(grep("GD3",dup_lipid_neg$Class))!=0){
  GD3 <- dup_lipid_neg[grep("GD3",dup_lipid_neg$Class),]
  if(length(grep("H$",GD3$LipidGroup))!=0){
    pr <- grep("H$",GD3$LipidGroup)
  }else{pr <- grep("HCOO",GD3$LipidGroup)}
  GD3 <- GD3[pr,]
}else{GD3 <- NULL}
####################
if(length(grep("GM1",dup_lipid_neg$Class))!=0){
  GM1 <- dup_lipid_neg[grep("GM1",dup_lipid_neg$Class),]
  if(length(grep("H$",GM1$LipidGroup))!=0){
    pr <- grep("H$",GM1$LipidGroup)
  }else{pr <- grep("HCOO",GM1$LipidGroup)}
  GM1 <- GM1[pr,]
}else{GM1 <- NULL}
####################
if(length(grep("GM2",dup_lipid_neg$Class))!=0){
  GM2 <- dup_lipid_neg[grep("GM2",dup_lipid_neg$Class),]
  if(length(grep("H$",GM2$LipidGroup))!=0){
    pr <- grep("H$",GM2$LipidGroup)
  }else{pr <- grep("HCOO$",GM2$LipidGroup)}
  GM2 <- GM2[pr,]
}else{GM2 <- NULL}
####################
if(length(grep("GM3",dup_lipid_neg$Class))!=0){
  GM3 <- dup_lipid_neg[grep("GM3",dup_lipid_neg$Class),]
  if(length(grep("H$",GM3$LipidGroup))!=0){
    pr <- grep("H$",GM3$LipidGroup)
  }else{pr <- grep("HCOO$",GM3$LipidGroup)}
  GM3 <- GM3[pr,]
}else{GM3 <- NULL}
####################
if(length(grep("GQ1b",dup_lipid_neg$Class))!=0){
  GQ1b <- dup_lipid_neg[grep("GQ1b",dup_lipid_neg$Class),]
  if(length(grep("H$",GQ1b$LipidGroup))!=0){
    pr <- grep("H$",GQ1b$LipidGroup)
  }else{pr <- grep("HCOO$",GQ1b$LipidGroup)}
  GQ1b <- GQ1b[pr,]
}else{GQ1b <- NULL}
####################
if(length(grep("GQ1c",dup_lipid_neg$Class))!=0){
  GQ1c <- dup_lipid_neg[grep("GQ1c",dup_lipid_neg$Class),]
  if(length(grep("H$",GQ1c$LipidGroup))!=0){
    pr <- grep("H$",GQ1c$LipidGroup)
  }else{pr <- grep("HCOO$",GQ1c$LipidGroup)}
  GQ1c <- GQ1c[pr,]
}else{GQ1c <- NULL}
####################
if(length(grep("GT1a",dup_lipid_neg$Class))!=0){
  GT1a <- dup_lipid_neg[grep("GT1a",dup_lipid_neg$Class),]
  if(length(grep("H$",GT1a$LipidGroup))!=0){
    pr <- grep("H$",GT1a$LipidGroup)
  }else{pr <- grep("HCOO$",GT1a$LipidGroup)}
  GT1a <- GT1a[pr,]
}else{GT1a <- NULL}
####################
if(length(grep("GT1b",dup_lipid_neg$Class))!=0){
  GT1b <- dup_lipid_neg[grep("GT1b",dup_lipid_neg$Class),]
  if(length(grep("H$",GT1b$LipidGroup))!=0){
    pr <- grep("H$",GT1b$LipidGroup)
  }else{pr <- grep("HCOO$",GT1b$LipidGroup)}
  GT1b <- GT1b[pr,]
}else{GT1b <- NULL}
####################
if(length(grep("GT1c",dup_lipid_neg$Class))!=0){
  GT1c <- dup_lipid_neg[grep("GT1c",dup_lipid_neg$Class),]
  if(length(grep("H$",GT1c$LipidGroup))!=0){
    pr <- grep("H$",GT1c$LipidGroup)
  }else{pr <- grep("HCOO$",GT1c$LipidGroup)}
  GT1c <- GT1c[pr,]
}else{GT1c <- NULL}
####################
if(length(grep("GT2",dup_lipid_neg$Class))!=0){
  GT2 <- dup_lipid_neg[grep("GT2",dup_lipid_neg$Class),]
  if(length(grep("H$",GT2$LipidGroup))!=0){
    pr <- grep("H$",GT2$LipidGroup)
  }else{pr <- grep("HCOO$",GT2$LipidGroup)}
  GT2 <- GT2[pr,]
}else{GT2 <- NULL}
####################
if(length(grep("GT3",dup_lipid_neg$Class))!=0){
  GT3 <- dup_lipid_neg[grep("GT3",dup_lipid_neg$Class),]
  if(length(grep("H$",GT3$LipidGroup))!=0){
    pr <- grep("H$",GT3$LipidGroup)
  }else{pr <- grep("HCOO$",GT3$LipidGroup)}
  GT3 <- GT3[pr,]
}else{GT3 <- NULL}
####################
if(length(grep("LdMePE",dup_lipid_neg$Class))!=0){
  LdMePE <- dup_lipid_neg[grep("LdMePE",dup_lipid_neg$Class),]
  if(length(grep("H$",LdMePE$LipidGroup))!=0){
    pr <- grep("H$",LdMePE$LipidGroup)
  }else{pr <- grep("HCOO",LdMePE$LipidGroup)}
  LdMePE <- LdMePE[pr,]
}else{LdMePE <- NULL}
####################
if(length(grep("LPA",dup_lipid_neg$Class))!=0){
  LPA <- dup_lipid_neg[grep("LPA",dup_lipid_neg$Class),]
  if(length(grep("H$",LPA$LipidGroup))!=0){
    pr <- grep("H$",LPA$LipidGroup)
  }else{pr <- grep("HCOO",LPA$LipidGroup)}
  LPA <- LPA[pr,]
}else{LPA <- NULL}
####################
if(length(grep("LPC",dup_lipid_neg$Class))!=0){
  LPC <- dup_lipid_neg[grep("LPC",dup_lipid_neg$Class),]
  if(length(grep("HCOO$",LPC$LipidGroup))!=0){
    pr <- grep("HCOO$",LPC$LipidGroup)
  }else{pr <- grep("H$",LPC$LipidGroup)}
  LPC <- LPC[pr,]
}else{LPC <- NULL}
####################
if(length(grep("LPE$",dup_lipid_neg$Class))!=0){
  LPE <- dup_lipid_neg[grep("LPE$",dup_lipid_neg$Class),]
  if(length(grep("H$",LPE$LipidGroup))!=0){
    pr <- grep("H$",LPE$LipidGroup)
  }else{pr <- grep("HCOO",LPE$LipidGroup)}
  LPE <- LPE[pr,]
}else{LPE <- NULL}
####################
if(length(grep("LPEt",dup_lipid_neg$Class))!=0){
  LPEt <- dup_lipid_neg[grep("LPEt",dup_lipid_neg$Class),]
  if(length(grep("H$",LPEt$LipidGroup))!=0){
    pr <- grep("H$",LPEt$LipidGroup)
  }else{pr <- grep("HCOO",LPEt$LipidGroup)}
  LPEt <- LPEt[pr,]
}else{LPEt <- NULL}
####################
if(length(grep("LPG",dup_lipid_neg$Class))!=0){
  LPG <- dup_lipid_neg[grep("LPG",dup_lipid_neg$Class),]
  if(length(grep("H$",LPG$LipidGroup))!=0){
    pr <- grep("H$",LPG$LipidGroup)
  }else{pr <- grep("HCOO",LPG$LipidGroup)}
  LPG <- LPG[pr,]
}else{LPG <- NULL}
####################
if(length(grep("LPI",dup_lipid_neg$Class))!=0){
  LPI <- dup_lipid_neg[grep("LPI",dup_lipid_neg$Class),]
  if(length(grep("H$",LPI$LipidGroup))!=0){
    pr <- grep("H$",LPI$LipidGroup)
  }else{pr <- grep("HCOO",LPI$LipidGroup)}
  LPI <- LPI[pr,]
}else{LPI <- NULL}
####################
if(length(grep("LPMe",dup_lipid_neg$Class))!=0){
  LPMe <- dup_lipid_neg[grep("LPMe",dup_lipid_neg$Class),]
  if(length(grep("H$",LPMe$LipidGroup))!=0){
    pr <- grep("H$",LPMe$LipidGroup)
  }else{pr <- grep("HCOO",LPMe$LipidGroup)}
  LPMe <- LPMe[pr,]
}else{LPMe <- NULL}
####################
if(length(grep("LPS",dup_lipid_neg$Class))!=0){
  LPS <- dup_lipid_neg[grep("LPS",dup_lipid_neg$Class),]
  if(length(grep("H$",LPS$LipidGroup))!=0){
    pr <- grep("H$",LPS$LipidGroup)
  }else{pr <- grep("HCOO",LPS$LipidGroup)}
  LPS <- LPS[pr,]
}else{LPS <- NULL}
####################
if(length(grep("LSM",dup_lipid_neg$Class))!=0){
  LSM <- dup_lipid_neg[grep("LSM",dup_lipid_neg$Class),]
  if(length(grep("HCOO$",LSM$LipidGroup))!=0){
    pr <- grep("HCOO$",LSM$LipidGroup)
  }else{pr <- grep("H$",LSM$LipidGroup)}
  LSM <- LSM[pr,]
}else{LSM <- NULL}
####################
if(length(grep("MGDG",dup_lipid_neg$Class))!=0){
  MGDG <- dup_lipid_neg[grep("MGDG",dup_lipid_neg$Class),]
  if(length(grep("HCOO",MGDG$LipidGroup))!=0){
    pr <- grep("HCOO",MGDG$LipidGroup)
  }else{pr <- grep("H$",MGDG$LipidGroup)}
  MGDG <- MGDG[pr,]
}else{MGDG <- NULL}
####################
if(length(grep("MGMG",dup_lipid_neg$Class))!=0){
  MGMG <- dup_lipid_neg[grep("MGMG",dup_lipid_neg$Class),]
  if(length(grep("HCOO",MGMG$LipidGroup))!=0){
    pr <- grep("HCOO",MGMG$LipidGroup)
  }else{pr <- grep("H$",MGMG$LipidGroup)}
  MGMG <- MGMG[pr,]
}else{MGMG <- NULL}
####################
if(length(grep("OAHFA",dup_lipid_neg$Class))!=0){
  OAHFA <- dup_lipid_neg[grep("OAHFA",dup_lipid_neg$Class),]
  if(length(grep("H$",OAHFA$LipidGroup))!=0){
    pr <- grep("H$",OAHFA$LipidGroup)
  }else{pr <- grep("HCOO",OAHFA$LipidGroup)}
  OAHFA <- OAHFA[pr,]
}else{OAHFA <- NULL}
####################
if(length(grep("^PA$",dup_lipid_neg$Class))!=0){
  PA <- dup_lipid_neg[grep("^PA$",dup_lipid_neg$Class),]
  if(length(grep("H$",PA$LipidGroup))!=0){
    pr <- grep("H$",PA$LipidGroup)
  }else{pr <- grep("HCOO",PA$LipidGroup)}
  PA <- PA[pr,]
}else{PA <- NULL}
####################
if(length(grep("PAF",dup_lipid_neg$Class))!=0){
  PAF <- dup_lipid_neg[grep("PAF",dup_lipid_neg$Class),]
  if(length(grep("HCOO$",PAF$LipidGroup))!=0){
    pr <- grep("HCOO$",PAF$LipidGroup)
  }else{pr <- grep("H$",PAF$LipidGroup)}
  PAF <- PAF[pr,]
}else{PAF <- NULL}
####################
if(length(grep("^PC$",dup_lipid_neg$Class))!=0){
  PC <- dup_lipid_neg[grep("^PC$",dup_lipid_neg$Class),]
  if(length(grep("HCOO$",PC$LipidGroup))!=0){
    pr <- grep("HCOO$",PC$LipidGroup)
  }else{pr <- grep("H$",PC$LipidGroup)}
  PC <- PC[pr,]
}else{PC <- NULL}
####################
if(length(grep("^PE$",dup_lipid_neg$Class))!=0){
  PE <- dup_lipid_neg[grep("^PE$",dup_lipid_neg$Class),]
  if(length(grep("H$",PE$LipidGroup))!=0){
    pr <- grep("H$",PE$LipidGroup)
  }else{pr <- grep("HCOO",PE$LipidGroup)}
  PE <- PE[pr,]
}else{PE <- NULL}
####################
if(length(grep("^PEt",dup_lipid_neg$Class))!=0){
  PEt <- dup_lipid_neg[grep("^PEt",dup_lipid_neg$Class),]
  if(length(grep("H$",PEt$LipidGroup))!=0){
    pr <- grep("H$",PEt$LipidGroup)
  }else{pr <- grep("HCOO",PEt$LipidGroup)}
  PEt <- PEt[pr,]
}else{PEt <- NULL}
####################
if(length(grep("^PG$",dup_lipid_neg$Class))!=0){
  PG <- dup_lipid_neg[grep("^PG$",dup_lipid_neg$Class),]
  if(length(grep("H$",PG$LipidGroup))!=0){
    pr <- grep("H$",PG$LipidGroup)
  }else{pr <- grep("HCOO",PG$LipidGroup)}
  PG <- PG[pr,]
}else{PG <- NULL}
####################
if(length(grep("phSM",dup_lipid_neg$Class))!=0){
  phSM <- dup_lipid_neg[grep("phSM",dup_lipid_neg$Class),]
  if(length(grep("HCOO",phSM$LipidGroup))!=0){
    pr <- grep("HCOO$",phSM$LipidGroup)
  }else{pr <- grep("H$",phSM$LipidGroup)}
  phSM <- phSM[pr,]
}else{phSM <- NULL}
####################
if(length(grep("^PI$",dup_lipid_neg$Class))!=0){
  PI <- dup_lipid_neg[grep("^PI$",dup_lipid_neg$Class),]
  if(length(grep("H$",PI$LipidGroup))!=0){
    pr <- grep("H$",PI$LipidGroup)
  }else{pr <- grep("HCOO",PI$LipidGroup)}
  PI <- PI[pr,]
}else{PI <- NULL}
####################
if(length(grep("PIP$",dup_lipid_neg$Class))!=0){
  PIP <- dup_lipid_neg[grep("PIP$",dup_lipid_neg$Class),]
  if(length(grep("H$",PIP$LipidGroup))!=0){
    pr <- grep("H$",PIP$LipidGroup)
  }else{pr <- grep("HCOO",PIP$LipidGroup)}
  PIP <- PIP[pr,]
}else{PIP <- NULL}
####################
if(length(grep("PIP2",dup_lipid_neg$Class))!=0){
  PIP2 <- dup_lipid_neg[grep("PIP2",dup_lipid_neg$Class),]
  if(length(grep("H$",PIP2$LipidGroup))!=0){
    pr <- grep("H$",PIP2$LipidGroup)
  }else{pr <- grep("HCOO",PIP2$LipidGroup)}
  PIP2 <- PIP2[pr,]
}else{PIP2 <- NULL}
####################
if(length(grep("PIP3",dup_lipid_neg$Class))!=0){
  PIP3 <- dup_lipid_neg[grep("PIP3",dup_lipid_neg$Class),]
  if(length(grep("H$",PIP3$LipidGroup))!=0){
    pr <- grep("H$",PIP3$LipidGroup)
  }else{pr <- grep("HCOO",PIP3$LipidGroup)}
  PIP3 <- PIP3[pr,]
}else{PIP3 <- NULL}
####################
if(length(grep("^PMe",dup_lipid_neg$Class))!=0){
  PMe <- dup_lipid_neg[grep("^PMe",dup_lipid_neg$Class),]
  if(length(grep("H$",PMe$LipidGroup))!=0){
    pr <- grep("H$",PMe$LipidGroup)
  }else{pr <- grep("HCOO",PMe$LipidGroup)}
  PMe <- PMe[pr,]
}else{PMe <- NULL}
####################
if(length(grep("^PS$",dup_lipid_neg$Class))!=0){
  PS <- dup_lipid_neg[grep("^PS$",dup_lipid_neg$Class),]
  if(length(grep("H$",PS$LipidGroup))!=0){
    pr <- grep("H$",PS$LipidGroup)
  }else{pr <- grep("HCOO",PS$LipidGroup)}
  PS <- PS[pr,]
}else{PS <- NULL}
####################
if(length(grep("^SM",dup_lipid_neg$Class))!=0){
  SM <- dup_lipid_neg[grep("^SM",dup_lipid_neg$Class),]
  if(length(grep("HCOO",SM$LipidGroup))!=0){
    pr <- grep("HCOO$",SM$LipidGroup)
  }else{pr <- grep("H$",SM$LipidGroup)}
  SM <- SM[pr,]
}else{SM <- NULL}
####################
if(length(grep("SoP",dup_lipid_neg$Class))!=0){
  SoP <- dup_lipid_neg[grep("SoP",dup_lipid_neg$Class),]
  if(length(grep("H$",SoP$LipidGroup))!=0){
    pr <- grep("H$",SoP$LipidGroup)
  }else{pr <- grep("HCOO",SoP$LipidGroup)}
  SoP <- SoP[pr,]
}else{SoP <- NULL}
####################
if(length(grep("SQDG",dup_lipid_neg$Class))!=0){
  SQDG <- dup_lipid_neg[grep("SQDG",dup_lipid_neg$Class),]
  if(length(grep("HCOO",SQDG$LipidGroup))!=0){
    pr <- grep("HCOO",SQDG$LipidGroup)
  }else{pr <- grep("H$",SQDG$LipidGroup)}
  SQDG <- SQDG[pr,]
}else{SQDG <- NULL}
####################
if(length(grep("SQMG",dup_lipid_neg$Class))!=0){
  SQMG <- dup_lipid_neg[grep("SQMG",dup_lipid_neg$Class),]
  if(length(grep("HCOO",SQMG$LipidGroup))!=0){
    pr <- grep("HCOO",SQMG$LipidGroup)
  }else{pr <- grep("H$",SQMG$LipidGroup)}
  SQMG <- SQMG[pr,]
}else{SQMG <- NULL}
####################
if(length(grep("ST",dup_lipid_neg$Class))!=0){
  ST <- dup_lipid_neg[grep("ST",dup_lipid_neg$Class),]
  if(length(grep("HCOO",ST$LipidGroup))!=0){
    pr <- grep("HCOO$",ST$LipidGroup)
  }else{pr <- grep("H$",ST$LipidGroup)}
  ST <- ST[pr,]
}else{ST <- NULL}

prior_adduct_neg <- rbind(Cer    ,    CerG1   ,  
                          CerG2 ,     CerG2GNAc1, CerG3   ,   CerG3GNAc1,
                          CerG3GNAc2, CerP ,           
                          cPA   ,     DGDG  ,    
                          DGMG ,      dMePE  ,    GD1a    ,   GD1b  ,    
                          GD2 ,       GD3    ,    GM1    ,    GM2    ,   
                          GM3 ,       GQ1b   ,    GQ1c    ,   GT1a  ,    
                          GT1b   ,    GT1c  ,     GT2    ,    GT3   ,    
                          LdMePE ,    LPA   ,     LPC  ,      LPE    ,   
                          LPEt ,      LPG    ,    LPI   ,     LPMe     , 
                          LPS   ,     LSM    ,    MGDG    ,  
                          MGMG  ,     OAHFA   ,   PA     ,    PAF     ,  
                          PC ,        PE  ,       PEt ,       PG     ,   
                          phSM  ,     PI     ,    PIP  ,      PIP2    ,  
                          PIP3 ,      PMe   ,     PS     ,     
                          SM   ,      SoP  ,     
                          SQMG    ,   ST)
unique_adduct <- rbind(prior_adduct_pos,prior_adduct_neg)
print("##############9999999999999999999")
###判断是否有遗漏的脂质
if(length(setdiff(rm_dup$Group.1,unique_adduct$lipid))==0){
  all <- cbind(unique_adduct[,c(1:17)][match(rm_dup$Group.1,unique_adduct$lipid),],rm_dup)
  all_lipid <- rbind(all[,-which(colnames(all)=="Group.1")],unique_dup)[,-c(1:2)]
  colnames(all_lipid)[which(colnames(all_lipid) == 'rt')] <- "RT-(min)"
  all_lipid <- rbind(all_lipid,unique_lipid)
}else{
  mis <- cbind(duplicate_lipid[which(duplicate_lipid$lipid==setdiff(rm_dup$Group.1,unique_adduct$lipid))[1],c(1:17)],rm_dup[match(setdiff(rm_dup$Group.1,unique_adduct$lipid),rm_dup$Group.1),])
  unique_adduct <- rbind(unique_adduct,mis[,-which(colnames(mis)=="Group.1")])
  all <- cbind(unique_adduct[,c(1:17)][match(rm_dup$Group.1,unique_adduct$lipid),],rm_dup)
  all_lipid <- rbind(all[,-which(colnames(all)=="Group.1")],unique_dup)[,-c(1:2)]
  colnames(all_lipid)[which(colnames(all_lipid) == 'rt')] <- "RT-(min)"
  all_lipid <- rbind(all_lipid,unique_lipid)
}
#stop()
print("###############+++++++++++++++++++")
##########################################################################################定量计算
blk_feature <- all_lipid[which(is.na(all_lipid$isotopes)),]
#去除同位素峰
isotopes<- all_lipid[c(grep("\\[M\\]",all_lipid$isotopes),
                       which(all_lipid$isotopes == "")),]
all_lipid <- rbind(isotopes,blk_feature)
#all_lipid <- all_lipid[-which(is.na(all_lipid$LipidIon)),]
cat("ZeroValue Removing...\n")
###zero check
zero_check <- function(){
  check_zero <- all_lipid[,-c(1:15)]
  numb.zero <- sapply(seq(nrow(check_zero)), function(i){
    check.num.zero <- sum(check_zero[i,]== 0)#get zero value rows
  })
  numb.sample <- ncol(check_zero)
  idx.check <- which(numb.zero >= numb.sample*2/3)
  #check_zero <- check_zero[-idx.check,]
}
zero_rows <- zero_check()
# write.csv(zero.data,"zero.rows.csv",row.names = FALSE)
if(length(zero_rows)==0){
  all_lipid <- all_lipid
}else{
  all_lipid <- all_lipid[-zero_rows,]
}
#write.xlsx(all_lipid,'after_dup.xlsx')
print("###############+1+1+1+1+1")
##形成内标信息
IS_project <- read.csv(extrac_IS)
colnames(IS_project)[2] <- "IS"
IS_project_pos <- IS_project[which(IS_project$polarity=='POS'),]
IS_project_neg <- IS_project[-which(IS_project$polarity=='POS'),]
#IS_project_neg$IS_adduct <- gsub('-H','+H',IS_project_neg$IS_adduct,)
#IS_df_pos<-separate(IS_project_pos,IS_adduct,into = c("IS","adduct"),sep = '\\+')# 
#IS_df_neg<-separate(IS_project_neg,IS_adduct,into = c("IS","adduct"),sep = '\\+')# 
#ff <- which(colnames(IS_project_pos)=='from.file')
if(length(grep('Na',all_lipid$LipidGroup[grep('^DG$',all_lipid$Class)]))|###check DG or MG whether in the data
   length(grep('Na',all_lipid$LipidGroup[grep('^MG$',all_lipid$Class)]))!=0){
  dgg <- all_lipid[grep("Na",all_lipid$LipidGroup)[grep("^DG$",all_lipid$Class[grep("Na",all_lipid$LipidGroup)])],]
  if(length(grep("Na",all_lipid$LipidGroup)[grep("^DG$",all_lipid$Class[grep("Na",all_lipid$LipidGroup)])])==0){
    all_lipid <- all_lipid
    #IS_project_pos <- IS_project_pos
  }else{
    all_lipid <- all_lipid[-grep("Na",all_lipid$LipidGroup)[grep("^DG$",all_lipid$Class[grep("Na",all_lipid$LipidGroup)])],]
    dmg_IS <- IS_project_pos[grep("Na",IS_project_pos$IS)[grep("DG",IS_project_pos$IS[grep("Na",IS_project_pos$IS)])],]
    #IS_project_pos <- IS_project_pos[-grep("Na",IS_project_pos$IS)[grep("DG",IS_project_pos$IS[grep("Na",IS_project_pos$IS)])],]
    if(length(grep("Na",IS_project_pos$IS)[grep("DG",IS_project_pos$IS[grep("Na",IS_project_pos$IS)])])!=0){
      IS_project_pos <- IS_project_pos[-grep("Na",IS_project_pos$IS)[grep("DG",IS_project_pos$IS[grep("Na",IS_project_pos$IS)])],]
    }else{
      IS_project_pos = IS_project_pos
    }	


  }
  mgg <- all_lipid[grep("Na",all_lipid$LipidGroup)[grep("^MG$",all_lipid$Class[grep("Na",all_lipid$LipidGroup)])],]
  if(length(grep("Na",all_lipid$LipidGroup)[grep("^MG$",all_lipid$Class[grep("Na",all_lipid$LipidGroup)])])==0){
    all_lipid <- all_lipid
  }else{
    all_lipid <- all_lipid[-grep("Na",all_lipid$LipidGroup)[grep("^MG$",all_lipid$Class[grep("Na",all_lipid$LipidGroup)])],]
  }
  IS_project_pos <- separate(IS_project_pos,IS,into = c("IS","class"),sep = '\\+')
  IS_project_pos <- IS_project_pos[,-3]
  IS_df_pos_mean <- aggregate(IS_project_pos[,-c(1:4)],by=list(IS_project_pos$IS),sum,drop = FALSE)
  dmg <- rbind(dgg,mgg)
  
}else{
  IS_project_pos <- separate(IS_project_pos,IS,into = c("IS","class"),sep = '\\+')
  IS_project_pos <- IS_project_pos[,-3]
  IS_df_pos_mean <- aggregate(IS_project_pos[,-c(1:4)],by=list(IS_project_pos$IS),sum,drop = FALSE)
}
IS_project_neg$IS <- gsub('-H','+H',IS_project_neg$IS,)
IS_project_neg <- separate(IS_project_neg,IS,into = c("IS","class"),sep = '\\+')
IS_project_neg <- IS_project_neg[,-3]
IS_df_neg_mean <- aggregate(IS_project_neg[,-c(1:4)],by=list(IS_project_neg$IS),sum,drop = FALSE)
IS_df_pos_mean <- IS_df_pos_mean %>% add_column(IS_df_pos_mean$Group.1,.after = 'Group.1')
colnames(IS_df_pos_mean)[2] <- 'IS'

IS_df_pos_mean <- separate(IS_df_pos_mean,IS,into = c("chain","class"),sep = ' ')

print("###############+2+2+2+2+2+2+2+2+2+2+2+2+2")
###替换未检测到到内标
#pos_instead <- c('PS','PI','PG','Cer')
if(length(grep('PS',IS_df_pos_mean$class))==0){
  ps <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/1000)
  ps$Group.1<- gsub('PC','PS',ps$Group.1)
  ps$class <- 'PS'
}else{ps <- NULL}
if(length(grep('PI',IS_df_pos_mean$class))==0){
  ppi <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/1000)
  ppi$Group.1<- gsub('PC','PI',ppi$Group.1)
  ppi$class <- 'PI'
}else{ppi <- NULL}
if(length(grep('PG',IS_df_pos_mean$class))==0){
  pg <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/50)
  pg$Group.1<- gsub('PC','PG',pg$Group.1)
  pg$class <- 'PG'
}else{pg <- NULL}
if(length(grep('Cer',IS_df_pos_mean$class))==0){
  cer <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/5)
  #cer$Group.1<- gsub('PC','Cer',cer$Group.1)
  cer$Group.1 <- "15:0-d18:1(d7) Cer"
  cer$chain <- "15:0-d18:1(d7)"
  cer$class <- 'Cer'
}else{cer <- NULL}

if(length(grep('^PE',IS_df_pos_mean$class))==0){
  pe <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/100)
  pe$Group.1<- gsub('PC','PE',pe$Group.1)
  pe$class <- 'PE'
}else{pe <- NULL}

if(length(grep('SM',IS_df_pos_mean$class))==0){
  sm <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/5)
  #sm$Group.1<- gsub('PC','SM',sm$Group.1)
  sm$Group.1 <- "18:1(d9) SM"
  sm$chain <- "18:1(d9)"
  sm$class <- 'SM'
}else{sm <- NULL}

if(length(grep('Chol',IS_df_pos_mean$class))==0){
  ches <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/1000)
  #ches$Group.1<- gsub('PC','Chol Ester',ches$Group.1)
  ches$Group.1 <- "18:1(d7) Chol Ester"
  ches$class <- 'Chol Ester'
  ches$chain <- "18:1(d7)"
}else{ches <- NULL}

if(length(grep('DG',IS_df_pos_mean$class))==0){
  dgh4 <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/1000)
  dgh4$Group.1<- gsub('PC','DG',dgh4$Group.1)
  dgh4$class <- 'DG'
}else{dgh4 <- NULL}

if(length(grep('PA',IS_df_pos_mean$class))==0){
  pa <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/50)
  pa$Group.1<- gsub('PC','PA',pa$Group.1)
  pa$class <- 'PA'
}else{pa <- NULL}

if(length(grep('TG',IS_df_pos_mean$class))==0){
  tg <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/5)
  #tg$Group.1<- gsub(' PC','-15:0 TG',tg$Group.1)
  tg$Group.1 <- "15:0-18:1(d7)-15:0 TG"
  tg$chain <- "15:0-18:1(d7)-15:0"
  tg$class <- 'TG'
}else{tg <- NULL}
# if(length(grep('DG+Na',IS_df_pos_mean$class))==0){
#   dgna <- cbind(IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),1:3],IS_df_pos_mean[which(IS_df_pos_mean$class=='PC'),-c(1:3)]/100)
#   dgna$Group.1<- gsub('PC','DG+Na',dgna$Group.1)
#   dgna$class <- 'DG+Na'
# }else{dgna <- NULL}



if(length(colnames(IS_df_pos_mean))==4){
  colnames(IS_df_pos_mean)[4] <- colnames(IS_project_pos)[4]
  if(!is.null(ps)){
    colnames(ps)[4] <- colnames(IS_project_pos)[4]
  }
  if(!is.null(ppi)){
    colnames(ppi)[4] <- colnames(IS_project_pos)[4]
  }
  if(!is.null(pg)){
    colnames(pg)[4] <- colnames(IS_project_pos)[4]
  }
  if(!is.null(cer)){
    colnames(cer)[4] <- colnames(IS_project_pos)[4]
  }
  if(!is.null(pe)){
    colnames(pe)[4] <- colnames(IS_project_pos)[4]
  }
  if(!is.null(sm)){
    colnames(sm)[4] <- colnames(IS_project_pos)[4]
  }
  if(!is.null(ches)){
    colnames(ches)[4] <- colnames(IS_project_pos)[4]
  }
  if(!is.null(dgh4)){
    colnames(dgh4)[4] <- colnames(IS_project_pos)[4]
  }
  if(!is.null(pa)){
    colnames(pa)[4] <- colnames(IS_project_pos)[4]
  } 
  if(!is.null(tg)){
    colnames(tg)[4] <- colnames(IS_project_pos)[4]
  } 
  # if(!is.null(dgna)){
  #   colnames(dgna)[4] <- colnames(IS_project_pos)[4]
  # }
}
IS_df_pos_mean <- rbind(IS_df_pos_mean,ps,ppi,pg,cer,pe,sm,ches,dgh4,pa,tg)#用来计算比???
write_csv(IS_df_pos_mean,'IS_df_pos_mean.csv')
print("###############++3+3+3++3+3+3+3+3+33+3+")
########################################################
IS_df_neg_mean <- IS_df_neg_mean %>% add_column(IS_df_neg_mean$Group.1,.after = 'Group.1')
colnames(IS_df_neg_mean)[2] <- 'IS'
IS_df_neg_mean <- separate(IS_df_neg_mean,IS,into = c("chain","class"),sep = ' ')
#neg_instead <- c('PS','PI','PA','LPE')
if(length(grep('PS',IS_df_neg_mean$class))==0){
  nps <- cbind(IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),1:3],IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),-c(1:3)]/1000)
  nps$Group.1<- gsub('PC','PS',nps$Group.1)
  nps$class <- 'PS'
}else{nps <- NULL}
if(length(grep('PI',IS_df_neg_mean$class))==0){
  npi <- cbind(IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),1:3],IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),-c(1:3)]/100)
  npi$Group.1<- gsub('PC','PI',npi$Group.1)
  npi$class <- 'PI'
}else{npi <- NULL}
if(length(grep('PA',IS_df_neg_mean$class))==0){
  pa <- cbind(IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),1:3],IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),-c(1:3)]/50)
  pa$Group.1<- gsub('PC','PA',pa$Group.1)
  pa$class <- 'PA'
}else{pa <- NULL}
if(length(grep('LPE',IS_df_neg_mean$class))==0){
  lpe <- cbind(IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),1:3],IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),-c(1:3)]/10)
  #lpe$Group.1<- gsub('PC','LPE',lpe$Group.1)
  lpe$Group.1 <- "18:1(d7) LPE"
  lpe$chain <- "18:1(d7)"
  lpe$class <- 'LPE'
}else{lpe <- NULL}

if(length(grep('Cer',IS_df_neg_mean$class))==0){
  ncer <- cbind(IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),1:3],IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),-c(1:3)]*10)
  #ncer$Group.1<- gsub('PC','Cer',ncer$Group.1)
  ncer$Group.1 <- "15:0-d18:1(d7) Cer"
  ncer$chain <- "15:0-d18:1(d7)"
  ncer$class <- 'Cer'
}else{ncer <- NULL}

if(length(grep('^PE',IS_df_neg_mean$class))==0){
  npe <- cbind(IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),1:3],IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),-c(1:3)]/10)
  npe$Group.1<- gsub('PC','PE',npe$Group.1)
  npe$class <- 'PE'
}else{npe <- NULL}

if(length(grep('PG',IS_df_neg_mean$class))==0){
  npg <- cbind(IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),1:3],IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),-c(1:3)])
  npg$Group.1<- gsub('PC','PG',npe$Group.1)
  npg$class <- 'PG'
}else{npg <- NULL}

if(length(grep('SM',IS_df_neg_mean$class))==0){
  nsm <- cbind(IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),1:3],IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),-c(1:3)]/2)
  #nsm$Group.1<- gsub('PC','SM',npe$Group.1)
  nsm$Group.1 <- "18:1(d9) SM"
  nsm$chain <- "18:1(d9)"
  nsm$class <- 'SM'
}else{nsm <- NULL}

if(length(grep('LPC',IS_df_neg_mean$class))==0){
  lpc <- cbind(IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),1:3],IS_df_neg_mean[which(IS_df_neg_mean$class=='PC'),-c(1:3)]/10)
  #lpe$Group.1<- gsub('PC','LPE',lpe$Group.1)
  lpc$Group.1 <- "18:1(d7) LPC"
  lpc$chain <- "18:1(d7)"
  lpc$class <- 'LPC'
}else{lpc <- NULL}









if(length(colnames(IS_df_neg_mean))==4){
  colnames(IS_df_neg_mean)[4] <- colnames(IS_project_neg)[4]
  if(!is.null(nps)){
    colnames(nps)[4] <- colnames(IS_project_neg)[4]
  }
  if(!is.null(npi)){
    colnames(npi)[4] <- colnames(IS_project_neg)[4]
  }
  if(!is.null(pa)){
    colnames(pa)[4] <- colnames(IS_project_neg)[4]
  }
  if(!is.null(lpe)){
    colnames(lpe)[4] <- colnames(IS_project_neg)[4]
  }
  
  if(!is.null(ncer)){
    colnames(ncer)[4] <- colnames(IS_project_neg)[4]
  }
  
  if(!is.null(npe)){
    colnames(npe)[4] <- colnames(IS_project_neg)[4]
  }
  if(!is.null(npg)){
    colnames(npg)[4] <- colnames(IS_project_neg)[4]
  }
  if(!is.null(nsm)){
    colnames(nsm)[4] <- colnames(IS_project_neg)[4]
  }
  if(!is.null(lpc)){
    colnames(lpc)[4] <- colnames(IS_project_neg)[4]
  }
  
}
IS_df_neg_mean <- rbind(IS_df_neg_mean,nps,npi,pa,lpe,ncer,npe,npg,nsm,lpc)#用来计算比???
print("###############++4+4++4+4+4+4+4+44+44+4+4+4+4++4+4+44+4+4")
#######计算比???
# all_lipid$ms1name <- all_lipid$LipidIon
# colnames(all_lipid)[which(colnames(all_lipid)=='ms1name')]='lipidm'
lipid_cal <- all_lipid#separate(all_lipid,lipidm,into = c("class","chaine"),sep = '\\(')# 形成class???
lipid_cal$polarity <- gsub("[^\\D.]", "", lipid_cal$polarity, perl = TRUE)#去掉pos和neg前的数字
lipid_cal$polarity <- toupper(lipid_cal$polarity)
#calculate pos
lipid_cal_pos <- lipid_cal[which(lipid_cal$polarity=='POS'),]
lipid_cal_pos <- lipid_cal_pos[order(lipid_cal_pos$Class),]
#write.csv(lipid_cal_pos,'lipid_cal_pos.csv')
IS_df_pos_mean <- IS_df_pos_mean[order(IS_df_pos_mean$class),]
#sum(lipid_cal_pos$class==)
IS_class <- prior$IS[match(lipid_cal_pos$Class,prior$Class)]
#######################################

panduan = match(lipid_cal_pos$Class,prior$Class)
print("没有匹配上的class")
print(unique(lipid_cal_pos$Class[is.na(panduan)]))
print("########### lipid_cal_pos$Class ####### 因该会多一些")
print(unique(lipid_cal_pos$Class))
print("########### prior$Class#######")
print(unique(prior$Class))
print("########### IS_class ####### 因该会多一些")
print(unique(IS_class))
print("########### IS_df_pos_mean #######需要多一些才行。")
print(unique(IS_df_pos_mean$Group.1))

#########################################




ISl <- NULL
for (i in 1:length(IS_class)) {
  ISla <- NULL
  ISlb <- IS_df_pos_mean[which(IS_class[i]==IS_df_pos_mean$Group.1),]
  #print(IS_class[i])
  #print(IS_class[i] %in% IS_df_pos_mean$Group.1)
  ISlb <- rbind(ISlb,ISla)
  ISl <- rbind(ISl,ISlb)
}
#write.csv(ISl,'ISl.csv')

print("###############+5+5+5+5+5+5+5++5+5+5+5+5+5+5+5+5+5+5")
#
factor <- prior[!is.na(prior$factor.ng),]
fac_sheet2 <- factor[,-c(4,6)]
factor <- prior[which(!duplicated(prior$factor.ng)),]
factor <- factor[!is.na(factor$factor.ng),]

colnames(fac_sheet2) <- c('Class'	,'IS'	,'pos',	'neg',	'prior'	,'factor ng',	'IS Volume(uL)',	'IS con.(ug/mL)')
factor <- factor[,c(1:2,8)]
if(ncol(ISl)==4){
  fac <- bind_cols(replicate(length(colnames(ISl)[4]),factor$factor.ng, simplify = FALSE))#复制factor???
  colnames(fac) <- colnames(lipid_cal_pos)[16]
}else{
  fac <- bind_cols(replicate(length(colnames(ISl[,-c(1:3)])),factor$factor.ng, simplify = FALSE))#复制factor???
  colnames(fac) <- colnames(ISl[,-c(1:3)])
}

factor <- cbind(factor[,1:2],fac)
fc_class <- ISl$Group.1
fcl <- NULL
factor_pos_neg <- factor[!duplicated(factor$IS),]
for (i in 1:length(fc_class)) {
  fcla <- NULL
  fclb <- factor_pos_neg[which(fc_class[i]==factor_pos_neg$IS),]
  fclb <- rbind(fclb,fcla)
  fcl <- rbind(fcl,fclb)
}
print("###############+6+6++6+6+6++66+6+6+6+6+6+6+")
####weight
file_W <- dir()[grep("eight",dir(),fixed = F)]
weight <- openxlsx::read.xlsx(file_W)
wt <- weight[,which(!is.na(weight[1,]))]
wt <- wt[order(wt[,1]),]%>% t()
#wt <- wt[,-which(is.na(wt[1,]))] %>% t()
qcc <- data.frame(colnames(fcl)[grep('QC',colnames(fcl))],rep(wt[2,1],length(colnames(fcl)[grep('QC',colnames(fcl))]))) %>% t()
rownames(qcc) <- rownames(wt)
wt <- cbind(wt,qcc)
if(ncol(wt)==1){
  aa <- wt[2,]
  names(aa) <- 1
  wtt <- bind_rows(replicate(nrow(fcl),aa, simplify = FALSE))
}else{
  wtt <- bind_rows(replicate(nrow(fcl),wt[2,], simplify = FALSE))
}
print("###############+7+7+7+7+7+7+7+7+7+7+7+7+7")
colnames(wtt) <- wt[1,]
wtt=as.data.frame(lapply(wtt,as.numeric))
aaa = lipid_cal_pos[,-c(1:15)]
bbb = ISl[,-c(1:3)]
ccc = fcl[,-c(1:2)]
ratio_pos <- aaa/bbb*ccc#/wtt
#ratio_pos <- lipid_cal_pos[,-c(1:15)]/ISl[,-c(1:3)]*fcl[,-c(1:2)]#/wtt
ratio_pos <- ratio_pos/wtt
#防止脂质同时被识别为内标造成绝对量为相同数值，无法进行参数检验
if(length(which(apply(ratio_pos, 1, mean)==ratio_pos[,1]))!=0&ncol(ratio_pos)>1){
  constant_rows <- which(apply(ratio_pos, 1, mean)==ratio_pos[,1])
  ratio_pos <- ratio_pos[-constant_rows,]
  cal_pos <- cbind(lipid_cal_pos[-constant_rows,c(1:15)],ratio_pos)
}else{cal_pos <- cbind(lipid_cal_pos[,c(1:15)],ratio_pos)}

#############################################################################calculate neg
print("###############+8+8+8++8+8+8+8++8+8+")
lipid_cal_neg <- lipid_cal[which(lipid_cal$polarity=='NEG'),]
lipid_cal_neg <- lipid_cal_neg[order(lipid_cal_neg$Class),]
#write.csv(lipid_cal_neg,'lipid_cal_neg.csv')
IS_df_neg_mean <- IS_df_neg_mean[order(IS_df_neg_mean$class),]
#sum(lipid_cal_neg$class==)
IS_class_neg <- prior$IS[match(lipid_cal_neg$Class,prior$Class)]

######################################
panduan2 = match(lipid_cal_neg$Class,prior$Class)
print("没有匹配上的class")
print(unique(lipid_cal_neg$Class[is.na(panduan2)]))
print("########### lipid_cal_neg$Class ####### 因该会多一些")
print(unique(lipid_cal_neg$Class))
print("########### prior$Clas neg#######")
print(unique(prior$Class))
print("########### IS_class neg ####### 因该会多一些")
print(unique(IS_class_neg))
print("########### IS_df_neg_mean #####因该多一些才好##")
print(unique(IS_df_neg_mean$Group.1))
###############################################




ISl_neg <- NULL
for (i in 1:length(IS_class_neg)) {
  ISla_neg <- NULL
  ISlb_neg <- IS_df_neg_mean[which(IS_class_neg[i]==IS_df_neg_mean$Group.1),]
  ISlb_neg <- rbind(ISlb_neg,ISla_neg)
  ISl_neg <- rbind(ISl_neg,ISlb_neg)
}
###
print("###############+9+9+9+9+9+9+9+9+9+9+9+9+9+9+9+9+9+9")
fc_class_neg <- ISl_neg$Group.1
fcl_neg <- NULL
for (i in 1:length(fc_class_neg)) {
  fcla_neg <- NULL
  fclb_neg <- factor_pos_neg[which(fc_class_neg[i]==factor_pos_neg$IS),]
  fclb_neg <- rbind(fclb_neg,fcla_neg)
  fcl_neg <- rbind(fcl_neg,fclb_neg)
}
####weight
# wt <- openxlsx::read.xlsx("Weight.xlsx")
# wt <- wt[order(wt$Sample.Name),]
# wt <- wt[,-which(is.na(wt[1,]))] %>% t()
if(ncol(wt)==1){
  aa <- wt[2,]
  names(aa) <- 1
  wtt_neg <- bind_rows(replicate(nrow(fcl_neg),aa, simplify = FALSE))
}else{
  wtt_neg <- bind_rows(replicate(nrow(fcl_neg),wt[2,], simplify = FALSE))
}
print("###############20202020200202002020202")
colnames(wtt_neg) <- wt[1,]
wtt_neg=as.data.frame(lapply(wtt_neg,as.numeric))

ddd = lipid_cal_neg[,-c(1:15)]
eee = ISl_neg[,-c(1:3)]
fff = fcl_neg[,-c(1:2)]
ratio_neg <- ddd/eee*fff#/wtt
#ratio_neg <- lipid_cal_neg[,-c(1:15)]/ISl_neg[,-c(1:3)]*fcl_neg[,-c(1:2)]#/wtt
ratio_neg <- ratio_neg/wtt_neg
if(length(which(apply(ratio_neg, 1, mean)==ratio_neg[,1]))!=0&ncol(ratio_neg)>1){
  constant_rows <- which(apply(ratio_neg, 1, mean)==ratio_neg[,1])
  ratio_neg <- ratio_neg[-constant_rows,]
  cal_neg <- cbind(lipid_cal_neg[-constant_rows,c(1:15)],ratio_neg)
}else{cal_neg <- cbind(lipid_cal_neg[,c(1:15)],ratio_neg)}
#write.csv(ISl,'ISl.csv')
#ratio_neg <- lipid_cal_neg[,-c(1:15,34)]/ISl_neg[,-c(1:3)]
print("###############--------212121212121212121211")
##DG和MG脂质单独计算
if(FALSE){
#if(exists('dmg')){
  ###add DG+Na and MG+Na
  dmg_ISl <- NULL
  for (i in 1:nrow(dmg)) {
    dmg_ISa <- NULL
    dmg_ISb <- dmg_IS
    dmg_ISb <- rbind(dmg_ISb,dmg_ISa)
    dmg_ISl <- rbind(dmg_ISl,dmg_ISb)
  }
  #ff <- which(colnames(dmg_ISl)=='from.file')
  dmg_cal <- dmg[,-c(1:15)]/dmg_ISl[,-c(1:4)]*fcl[which(fcl$Class=='DG')[1:nrow(dmg)],-c(1:2)]/wtt[1:nrow(dmg),]
  dmg_cal_info <- cbind(dmg[,1:15],dmg_cal)
  ###
  all <- rbind(cal_pos,cal_neg,dmg_cal_info) %>% .[,-c(1:2,15)] 
}else{
  all <- rbind(cal_pos,cal_neg) %>% .[,-c(1:2,15)] 
}
print("###############----------+2+2+2+2+2+2+2++22+2++2++2+22+")
all$`RT-(min)` <- all$`RT-(min)`/60
all_file <- paste(project_name,'pos and neg-2.xlsx')
list_data <- list("Sheet1" = all, "Sheet2" = fac_sheet2)
openxlsx::write.xlsx(list_data,all_file)






