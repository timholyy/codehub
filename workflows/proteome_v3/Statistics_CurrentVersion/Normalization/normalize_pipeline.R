####################### normalize for omics Data #######################

#### import packages ####
library(RColorBrewer)
library(scales)
library(myplot)
library(openxlsx)
library(impute)
library(preprocessCore)
library(vsn)
library(sva)
library(cluster)
library(dendextend)
library(MetNormalizer)
library(htmltools)
library(pca3d)
library(e1071)
library(demoData)
library(stringr)
library(ggplot2)
#### PCA plot ####
pca_plot<-function(data_mat,
                   sample_label,
                   sample_col,
                   log=T,
                   title="PCA plot"){
  if(log){
    log_data<-log2(data_mat)
  }
  else{
    log_data<-data_mat
  }

  # minimum imputation
  log_data[is.na(log_data)]<-min(log_data,na.rm = T)

  # pca
  pca<-prcomp(t(log_data),center = T)
  # pca<-prcomp(t(log_data),center = T,scale. = T)
  xlabs<-paste0("PC1:",summary(pca)$importance[2,1]*100,"% expl.var")
  ylabs<-paste0("PC2:",summary(pca)$importance[2,2]*100,"% expl.var")

  pca2d(pca,group = sample_label[colnames(log_data)],
        col =  sample_col[sample_label[colnames(log_data)]],
        radius = 0.1,
        labels.col =  sample_col[sample_label],
        legend = "topright",show.labels = T,
        axe.titles = c(xlabs,ylabs),
        show.group.labels = F)
  mtext(text = title,side = 3,cex = 2)
}

#### RSD calculation ####
RSD<-function(data){
  data_mean<-apply(data,2,FUN = function(x){return(mean(x,na.rm = T))})
  data_sd<-apply(data,2,FUN = function(x){return(sd(x,na.rm = T))})
  return(data_sd*100/data_mean)
}

#### reading the data ####
args <- commandArgs(T)
path <- as.character(args[1])
setwd(path)
# path <- getwd()
file_name <- as.character(args[2])
batch <- as.character(args[3])
impute <- as.numeric(args[4])
cutoff <- as.numeric(args[5])

if(length(args) != 5){
  message("5 parameters need: path | file name | batch | impute | qc")
}

setwd(path)
file_type <- tail(strsplit(file_name,split = "[.]")[[1]],n = 1)

if(file_type=="xls"){
  raw_data<-read.table(file = file_name,
                       fill=FALSE,
                       header=T,
                       sep="\t",
                       encoding='UTF-8',
                       quote = "",
                       stringsAsFactors = F,
                       check.names = F,
                       #comment.char = "@",
                       na.strings = c("Filtered","NA",""))

}else if(file_type=="txt"){
  raw_data<-read.table(file = file_name,
                       header = T,
                       sep = "\t",
                       fill = T,
                       stringsAsFactors = F,
                       check.names = F,
                       quote = "",
                       encoding='UTF-8',
                       na.strings = c("NA",""))

}else if(file_type=="csv"){
  raw_data<-read.csv(file = file_name,
                     sep=",",
                     encoding='UTF-8',
                     check.names=F,
                     stringsAsFactors = FALSE,
                     header=TRUE,
                     na.strings = c("NA",""))

}else if(file_type=="xlsx"){
  raw_data<-read.xlsx(xlsxFile = file_name,
                      sheet = 1,
                      colNames = T,
                      check.names = F,
                      na.strings = c("Filtered","NA",""), sep.names = " ")

}else{
  message("invalid file type")
}

if(file.exists("samples.txt")){
  sample_info<-read.table("samples.txt",
                          stringsAsFactors = F,
                          header = T,sep = "\t")
  rownames(sample_info)<-sample_info[,"id"]
}else{
  message("samples.txt is missing")
}

if(batch==1){
  if(sum(is.element(c("id","name","group"),colnames(sample_info)))!=3){
    message("columns id, name, group must in file samples.txt")
  }
  if(colnames(sample_info)[1]!="id"){
    message("first column of samples.txt must be id (samples names in the data)")
  }
}else{
  if(sum(is.element(c("id","name","group","batch","order"),colnames(sample_info)))!=5){
    message("columns id, name, group, batch and order must in file samples.txt")
  }
  if(colnames(sample_info)[1]!="id"){
    message("first column of samples.txt must be id (samples names in the data)")
  }
}

data_mat<-raw_data[sample_info$id]
data_mat<-as.data.frame(apply(data_mat,2,as.numeric))
data_mat[data_mat==0]<-NA
data_mat[data_mat==1]<-NA

if(length(unique(raw_data[,1]))==length(raw_data[,1])){
  rownames(data_mat)<-rownames(raw_data)<-raw_data[,1]
}else{
  rownames(data_mat)<-rownames(raw_data)<-paste0(seq(1,nrow(raw_data)),"_",raw_data[,1])
}
colnames(data_mat)<-sample_info[["name"]]
rownames(sample_info)<-sample_info[["name"]]
na_index<-is.na(data_mat)
cat("Missing counts of samples:\n",
    paste(colnames(data_mat),colSums(na_index),sep = " : "))

##############去除空值大于50%或80%的行###############################
data_mat<-data_mat[rowSums(na_index)<cutoff*ncol(data_mat),]

tags<-raw_data[rownames(data_mat),setdiff(colnames(raw_data),sample_info$id)]

#### generate label ####
sample_label<-setNames(sample_info[colnames(data_mat),"group"],
                       nm = colnames(data_mat))
sample_label<-as.factor(sample_label)

sample_col<-c("#00A08A","#F98400","#85D4E3","#F4B5BD","#9C964A","#CDC08C","#FAD77B",
              "#E6A0C4","#C6CDF7","#D8A499","#7294D4","#009540","#34a7e2", "#ba1723",
              "#f6b130","#94c221", "#ba1723", "#f6b130",
              "#eb6467", "#96bce5", "#94c221","#70ae46",
              "#4472c5", "#ed7d31","#dcc0f6" ,"#e2fee3", "#009540", "#34a7e2", "#ba1723", "#f6b130")[1:length(unique(sample_label))]

if(batch>1){
  batch_label<-setNames(sample_info[colnames(data_mat),"batch"],
                        nm = colnames(data_mat))
  batch_label<-as.factor(batch_label)

  batch_col <- c("#009540", "#34a7e2", "#ba1723", "#f6b130",
                 "#eb6467", "#96bce5", "#94c221","#70ae46",
                 "#4472c5", "#ed7d31","#dcc0f6" ,"#e2fee3","#70ae46",
                 "#4472c5", "#ed7d31","#dcc0f6" ,"#e2fee3")[1:length(unique(batch_label))]

}

#### split the data ####
# qc_index<-grep("QC",colnames(data_mat))# so the quality controls must named QC-XXX!
# if(length(qc_index)==0){
#   qc_mat<-FALSE
#   sample_mat<-data_mat
# }else{
#   qc_mat<-data_mat[,qc_index]
#   sample_mat<-data_mat[,-qc_index]
# }

#### raw data ####
cutoff_data<-cbind(tags,as.data.frame(data_mat))
write.csv(x = cutoff_data,
          file = "cutoff_data.csv",
          row.names = F,
          na = "")
p<-myplot({pca_plot(data_mat = data_mat,
                    sample_label = sample_label,
                    sample_col = sample_col,
                    title = "Raw data")})
plotsave(p,file = "Raw_data_PCA.png",
         width = 20,
         height = 20,
         units = "cm")
plotsave(p,file = "Raw_data_PCA.pdf",
         width = 20,
         height = 20,
         units = "cm")
if(batch>1){
  p<-myplot({pca_plot(data_mat = data_mat,
                      sample_label = batch_label,
                      sample_col = batch_col,
                      title = "Raw data")})
  plotsave(p,file = "Raw_data_PCA_batch.png",
           width = 20,
           height = 20,
           units = "cm")
  plotsave(p,file = "Raw_data_PCA_batch.pdf",
           width = 20,
           height = 20,
           units = "cm")
}
#############mean impute(均值填充）######################
# group <- unique(sample_info$group)
# inten <- data.frame(matrix(nrow = nrow(data_mat), ncol = 0))
# rownames(inten) <- rownames(data_mat)
# for(i in 1:length(group)){
#   inten1 <- data_mat[ ,sample_info$name[sample_info$group == group[i]]]
#   inten1[is.na(inten1)]= mean(as.matrix(inten1),na.rm=T) 
#   inten <- cbind(inten,inten1)
# }
# colnames(inten) <- sample_info$id
# mean_data<-cbind(tags,as.data.frame(inten))
# write.csv(x = mean_data,
#           file = "mean_data.csv",
#           row.names = F,
#           na = "")

##################missing value <80%######################
# count <- c()
# for(i in 1:ncol(data_mat)){
#   count[i] <- length(which(is.na(data_mat[,i]) == TRUE))
# }
#### impute ####
if(impute){
  temp_data<-log2(data_mat)
  temp_data<-as.data.frame(2^(impute.knn(as.matrix(temp_data))$data))
  colnames(temp_data)<-colnames(data_mat)
  knn_data<-cbind(tags,as.data.frame(temp_data))
  write.csv(x = knn_data,
            file = "knn_data.csv",
            row.names = F,
            na = "")
  
  data_mat<-temp_data

  cat("Missing counts of samples:\n",
      paste(colnames(data_mat),colSums(is.na(data_mat)),sep = " : "))
  #### knn data ####
  p<-myplot({pca_plot(data_mat = data_mat,
                      sample_label = sample_label,
                      sample_col = sample_col,
                      title = "KNN data")})
  plotsave(p,file = "KNN_data_PCA.png",
           width = 20,
           height = 20,
           units = "cm")
  plotsave(p,file = "KNN_data_PCA.pdf",
           width = 20,
           height = 20,
           units = "cm")
  if(batch>1){
    p<-myplot({pca_plot(data_mat = data_mat,
                        sample_label = batch_label,
                        sample_col = batch_col,
                        title = "KNN data")})
    plotsave(p,file = "KNN_data_PCA_batch.png",
             width = 20,
             height = 20,
             units = "cm")
    plotsave(p,file = "KNN_data_PCA_batch.pdf",
             width = 20,
             height = 20,
             units = "cm")
  }
  
  rm(temp_data)
}

log_data<-log2(data_mat)

#### vsn ####
vsn_mat<-2^(vsnMatrix(as.matrix(data_mat),verbose = F)@hx)
colnames(vsn_mat)<-colnames(data_mat)
vsn_data<-cbind(tags,as.data.frame(vsn_mat))
p<-myplot({pca_plot(data_mat = vsn_mat,
                    sample_label = sample_label,
                    sample_col = sample_col,
                    title = "VSN data")})
plotsave(p,file = "VSN_data_PCA.png",
         width = 20,
         height = 20,
         units = "cm")
plotsave(p,file = "VSN_data_PCA.pdf",
         width = 20,
         height = 20,
         units = "cm")

if(batch>1){
  p<-myplot({pca_plot(data_mat = vsn_mat,
                      sample_label = batch_label,
                      sample_col = batch_col,
                      title = "VSN data")})
  plotsave(p,file = "VSN_data_PCA_batch.png",
           width = 20,
           height = 20,
           units = "cm")
  plotsave(p,file = "VSN_data_PCA_batch.pdf",
           width = 20,
           height = 20,
           units = "cm")
}


write.csv(x = vsn_data,
          file = "vsn_data.csv",
          row.names = F,
          na = "")

#### quantile normalization ####
# quan_normed_mat<-as.data.frame(2^normalize.quantiles(as.matrix(log2(data_mat))))
# colnames(quan_normed_mat)<-colnames(data_mat)
# rownames(quan_normed_mat)<-rownames(data_mat)
# quan_normed_data<-cbind(tags,quan_normed_mat)
# p<-myplot({pca_plot(data_mat = quan_normed_mat,
#                     sample_label = sample_label,
#                     sample_col = sample_col,
#                     title = "Quantile data")})
# plotsave(p,file = "quantile_data_PCA.png",
#          width = 20,
#          height = 20,
#          units = "cm")
# plotsave(p,file = "quantile_data_PCA.pdf",
#          width = 20,
#          height = 20,
#          units = "cm")
# if(batch>1){
#   p<-myplot({pca_plot(data_mat = quan_normed_mat,
#                       sample_label = batch_label,
#                       sample_col = batch_col,
#                       title = "Quantile data")})
#   plotsave(p,file = "quantile_data_PCA_batch.png",
#            width = 20,
#            height = 20,
#            units = "cm")
#   plotsave(p,file = "quantile_data_PCA_batch.pdf",
#            width = 20,
#            height = 20,
#            units = "cm")
# 
# }
# 
# write.csv(x = quan_normed_data,
#           file = "quantile_data.csv",
#           row.names = F,
#           na = "")

#### eigenMS ####
# temp_pro<-cbind(rownames(data_mat),rownames(data_mat))
# set.seed(123)
# temp_data<-ProteoMM::eig_norm1(m = log2(data_mat),
#                                treatment = sample_label,
#                                prot.info = temp_pro)
# set.seed(123)
# em_normed_data<-ProteoMM::eig_norm2(rv = temp_data)
# em_normed_data<-2^em_normed_data$normalized[,-c(1,2)]
# colnames(em_normed_data)<-colnames(data_mat)
# 
# p<-myplot({pca_plot(data_mat = em_normed_data,
#                     sample_label = sample_label,
#                     sample_col = sample_col,
#                     title = "eigenMS data")})
# plotsave(p,file = "eigenMS_data_PCA.png",
#          width = 20,
#          height = 20,
#          units = "cm")
# plotsave(p,file = "eigenMS_data_PCA.pdf",
#          width = 20,
#          height = 20,
#          units = "cm")
# if(batch>1){
#   p<-myplot({pca_plot(data_mat = em_normed_data,
#                       sample_label = batch_label,
#                       sample_col = batch_col,
#                       title = "eigenMS data")})
#   plotsave(p,file = "eigenMS_data_PCA_batch.png",
#            width = 20,
#            height = 20,
#            units = "cm")
#   plotsave(p,file = "eigenMS_data_PCA_batch.pdf",
#            width = 20,
#            height = 20,
#            units = "cm")
# }
# 
# em_normed_data<-cbind(tags[rownames(em_normed_data),],em_normed_data)
# write.csv(x = em_normed_data,
#           file = "eigenMS_data.csv",
#           row.names = F,
#           na = "")

#中位数校正#
# median_data<-log2(data_mat)
# Median <- apply(log_data,2,median,na.rm=TRUE)
# for(i in 1:nrow(log_data)){
#   for(j in 1:ncol(log_data)){
#     median_data[i,j] <- 2^(log_data[i,j]/Median[j]*mean(Median,na.rm=TRUE))
#   }
# }
# Median_data<-cbind(tags,as.data.frame(median_data))
# p<-myplot({pca_plot(data_mat = median_data,
#                     sample_label = sample_label,
#                     sample_col = sample_col,
#                     title = "Median data")})
# plotsave(p,file = "Median_data_PCA.png",
#          width = 20,
#          height = 20,
#          units = "cm")
# plotsave(p,file = "Median_data_PCA.pdf",
#          width = 20,
#          height = 20,
#          units = "cm")
# 
# if(batch>1){
#   p<-myplot({pca_plot(data_mat = median_data,
#                       sample_label = batch_label,
#                       sample_col = batch_col,
#                       title = "VSN data")})
#   plotsave(p,file = "Median_data_PCA_batch.png",
#            width = 20,
#            height = 20,
#            units = "cm")
#   plotsave(p,file = "Median_data_PCA_batch.pdf",
#            width = 20,
#            height = 20,
#            units = "cm")
# }
# 
# 
# write.csv(x = Median_data,
#           file = "Median_data.csv",
#           row.names = F,
#           na = "")
# 
# QC <- qc_mat[(ncol(qc_mat)-apply(qc_mat,1,function(x){return(sum(is.na(x)))})) >=2 ,]
# cv <- apply(QC,1,sd,na.rm=TRUE)/apply(QC, 1, mean, na.rm=TRUE)*100
# median_cv <- as.character(round(median(cv),1))
# file_cv = paste0(path,"CV ", median_cv, "%%.png")
# png(filename = file_cv,width = 25,height = 18,units ="cm",bg="white",res=300)
# boxplot(cv,names=c("QC"),col="white",ylab="Coefficient of variation(%)",xlab="Condition",
#         cex=2,width = 0.95, outline=FALSE)
# dev.off()
# pdf(file = sub("\\.png",".pdf",file_cv),width = 15,height = 10)
# boxplot(cv,names=c("QC"),col="white",ylab="Coefficient of variation(%)",xlab="Condition",
#         cex=2,width = 0.95, outline=FALSE)
# dev.off()
# 
# break.points <- c(seq(0,1,by=0.05))
# Frequency <- table(cut(cv/100,break.points))
# label <- levels(cut(cv/100,break.points))
# x <- data.frame(label,as.vector(Frequency),type=rep("The CV of QC Distribution",length(Frequency)),stringsAsFactors = F)
# colnames(x) <- c("Label","Frequency","type")
# x$Label <- factor(x$Label,levels = x$Label)
# p <- ggplot(x,aes(x=Label,y=Frequency))+geom_bar(stat = "identity",width = 1,color="black", fill="white")+ theme_bw() +
#   labs(x="CV",y="Density")+
#   theme(
#     plot.margin = unit(c(1,2,1,2),"cm"),
#     panel.grid.minor = element_blank(),
#     panel.grid.major = element_blank(),
#     axis.title.x = element_text(size = 13,vjust = -5),
#     axis.title.y = element_text(size = 13,vjust = 8),
#     axis.text.y = element_text(size = 11, family = ""),
#     axis.line.y = element_line(size = 0.5),
#     axis.text.x = element_blank(),
#     axis.ticks.x = element_blank(),
#     strip.text = element_text(size = 20)
#   )+scale_y_continuous(limits = c(0,max(x$Frequency)*1.1))+
#   scale_x_discrete(expand = c(0.05,0.05))+
#   facet_grid(cols = vars(type), scales = "free", space = "free")
# 
# p <- ggdraw(p)
# for (i in 1:6) {
#   p <- p + annotate("segment",x=0.1708+(i-1)*0.1437,y=0.095,xend = 0.1708+(i-1)*0.1437,yend = 0.102) + 
#     draw_label(0.2*(i-1),x=0.1708+(i-1)*0.1437,y=0.08,size = 11)
# }
# p <- p + annotate("segment",x=0.3145,y=0.102,xend = 0.3145,yend = 0.85, color = "red")
# ggsave(filename = str_c(path, '/Evaluation/QC_CV.png'), plot = p,
#        device = "png",width = 22,height = 16,units ="cm",dpi=300)
# ggsave(str_c(path, '/Evaluation/QC_CV.pdf'),plot = p,device = "pdf",width = 8.64,height = 6.2)

#### ComBat ####
if(batch>1){
  combat_mat <- as.data.frame(2^(ComBat(dat = as.matrix(log_data),
                                        batch = sample_info$batch)))

  p<-myplot({pca_plot(data_mat = combat_mat,
                      sample_label = sample_label,
                      sample_col = sample_col,
                      title = "ComBat data")})
  plotsave(p,file = "ComBat_data_PCA.png",
           width = 20,
           height = 20,
           units = "cm")
  plotsave(p,file = "ComBat_data_PCA.pdf",
           width = 20,
           height = 20,
           units = "cm")

  p<-myplot({pca_plot(data_mat = combat_mat,
                      sample_label = batch_label,
                      sample_col = batch_col,
                      title = "ComBat data")})
  plotsave(p,file = "ComBat_data_PCA_batch.png",
           width = 20,
           height = 20,
           units = "cm")
  plotsave(p,file = "ComBat_data_PCA_batch.pdf",
           width = 20,
           height = 20,
           units = "cm")

  combat_data<-cbind(tags,combat_mat)
  write.csv(x = combat_data,
            file = "ComBat_data.csv",
            row.names = F,
            na = "")

}


if(batch>1){
  #### qc-normalization
  # qc_list<-list()
  # for(batch in unique(sample_info$batch)){
  #   qc_list[[batch]]<-data_mat[,sample_info$group=="QC"&sample_info$batch==batch]
  # }
  # names(qc_list)<-unique(sample_info$batch)
  # 
  # sample_list<-list()
  # for(batch in unique(sample_info$batch)){
  #   sample_list[[batch]]<-data_mat[,!sample_info$group=="QC"&sample_info$batch==batch]
  # }
  # names(sample_list)<-unique(sample_info$batch)
  # 
  # data_list<-list()
  # for(batch in unique(sample_info$batch)){
  #   data_list[[batch]]<-data_mat[,sample_info$batch==batch]
  # }
  # names(data_list)<-unique(sample_info$batch)
  # 
  # sample_mat<-data_mat[,!sample_info$group=="QC"]
  # qc_mat<-data_mat[,sample_info$group=="QC"]
  # 
  # 
  # qc_median<-apply(qc_mat, 1, function(x){median(x,na.rm = T)})
  # batch_qc_median<-sapply(as.list(qc_list), function(x){
  #   return(apply(x, 1, function(x){median(x,na.rm = T)}))
  # })
  # ratio_factor<-batch_qc_median/qc_median
  # for (batch in 1:length(data_list)) {
  #   data_list[[batch]]<- data_list[[batch]]/ratio_factor[,batch]
  # }
  # 
  # qcNormed_data_mat<-cbind.data.frame(data_list)
  # colnames(qcNormed_data_mat)<-colnames(data_mat)
  # 
  # missing_ratio<-sapply(data_list, function(x){
  #   return(rowSums(is.na(x))/ncol(x))
  # })
  # qcNormed_data<-qcNormed_data_mat[rowSums(missing_ratio>0.75)==0,]
  # qcNormed_data<-as.data.frame(2^impute.knn(as.matrix(log2(qcNormed_data)))$data)
  # 
  # p<-myplot({pca_plot(data_mat = qcNormed_data,
  #                     sample_label = sample_label,
  #                     sample_col = sample_col,
  #                     title = "QC-normalized data")})
  # plotsave(p,file = "QC-normalized_data_PCA.png",
  #          width = 20,
  #          height = 20,
  #          units = "cm")
  # plotsave(p,file = "QC-normalized_data_PCA.pdf",
  #          width = 20,
  #          height = 20,
  #          units = "cm")
  # 
  # p<-myplot({pca_plot(data_mat = qcNormed_data,
  #                     sample_label = batch_label,
  #                     sample_col = batch_col,
  #                     title = "QC-normalized data")})
  # plotsave(p,file = "QC-normalized_data_PCA_batch.png",
  #          width = 20,
  #          height = 20,
  #          units = "cm")
  # plotsave(p,file = "QC-normalized_data_PCA_batch.pdf",
  #          width = 20,
  #          height = 20,
  #          units = "cm")
  # 
  # qcNormed_data<-cbind(tags[rownames(qcNormed_data),],qcNormed_data)
  # write.table(x = qcNormed_data,
  #           file = "QC-normalized_data.txt", sep = "\t", quote=F)

  #### QC-SVR ####
  tmp_data<-cbind(tags[rownames(data_mat),c(2,2,2)],
                  data_mat)
  colnames(tmp_data)[c(1,2,3)]<-c("name","mz","rt")
  tmp_data$name <- rownames(tmp_data)
  write.csv(tmp_data,
            file = "data.csv",
            quote = FALSE,
            row.names = FALSE,
            fileEncoding = 'UTF-8')
  sample.info<-sample_info[,c("name","order","group","batch","group")]
  colnames(sample.info)<-c("sample.name","injection.order","class","batch","group")
  subject_index<-sample.info$class!= c("QC")
  sample.info$class[subject_index]<-sample.info$group[subject_index]<-c("Subject")
  write.csv(sample.info,
            file = "sample.info.csv",
            quote = FALSE,
            row.names = FALSE,
            fileEncoding = 'UTF-8')

  #MetNormalizer的使用方式
  path <- system.file("MetNormalizer", package = "demoData")
  file.copy(from = path, to = ".", overwrite = TRUE, recursive = TRUE)
  new.path <- file.path("./MetNormalizer")
  file.copy("data.csv", new.path, overwrite = TRUE, recursive = TRUE)
  file.copy("sample.info.csv",new.path, overwrite = TRUE, recursive = TRUE)
#  MetNormalizer(minfrac.qc = 0,
#                minfrac.sample = 0,
#                threads = 3,
#                peakplot = FALSE)
  metNor(
    ms1.data.name = "data.csv",
    sample.info.name = "sample.info.csv",
    minfrac.qc = 0,
    minfrac.sample = 0,
    optimization = TRUE,
    multiple = 5,
    threads = 3,
    path = new.path
  )
  path1 <- getwd()
  svr_mat<-read.csv(str_c(path1,"/MetNormalizer/svr_normalization_result/data_svr_normalization.csv"),
                    sep=",",
                    header=TRUE,
                    encoding='UTF-8',
                    check.names=F,
                    stringsAsFactors = FALSE,
                    na.strings = c("NA","","NaN"),
                    row.names = 2)
  colnames(svr_mat) <- str_replace_all(colnames(svr_mat), "Sample", "")
  svr_mat<-svr_mat[rownames(sample_info)]
  svr_mat[svr_mat==0]<-NA
  p<-myplot({pca_plot(data_mat = svr_mat,
                      sample_label = sample_label,
                      sample_col = sample_col,
                      title = "QC-SVR data")})
  plotsave(p,file = "QC-SVR_data_PCA.png",
           width = 20,
           height = 20,
           units = "cm")
  plotsave(p,file = "QC-SVR_data_PCA.pdf",
           width = 20,
           height = 20,
           units = "cm")

  p<-myplot({pca_plot(data_mat = svr_mat,
                      sample_label = batch_label,
                      sample_col = batch_col,
                      title = "QC SVR data")})
  plotsave(p,file = "QC-SVR_data_PCA_batch.png",
           width = 20,
           height = 20,
           units = "cm")
  plotsave(p,file = "QC-SVR_data_PCA_batch.pdf",
           width = 20,
           height = 20,
           units = "cm")
  svr_data<-cbind(tags[rownames(svr_mat),],svr_mat)
  write.csv(x = svr_data,
            file = "QC-svr-normalized_data.csv",
            row.names = F,
            na = "")
}

