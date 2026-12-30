# 载入程序包
library(actuar)
library(TeachingDemos) 
#windowsFonts( RMN=windowsFont("Times New Roman"))
library(openxlsx)
library(stringr)
library(ggplot2)
library(dplyr)

#参数：路径
args <- commandArgs(T)
path <- as.character(args[1])
setwd(path)
data <- read.table("domain_result",sep = "\t",header = FALSE,fill=TRUE,quote = "",encoding='UTF-8',check.names=F,stringsAsFactors=FALSE)
colnames(data)<-c("Protein_ID","code","Sequencelength","Pfam","Domain_id","Name","Start_location","Stop_location","Score","Status","Data","IPR","De")
data<-data[,-c(2,3,4,9,10,11,12,13)]
domain_all<-as.factor(data$Domain_id)
domain2all<-data[,1:4]
for (i in 1:length(levels(domain_all))) {
  extractdomain<-data[which(data$Domain_id==levels(domain_all)[i]),]
  domain2all[i,1]<-levels(domain_all)[i]
  domain2all[i,2]<-extractdomain$Name[1]
  domain2all[i,3]<-length(extractdomain[!duplicated(extractdomain[,1]),1])
  domain2all[i,4]<-str_c(extractdomain[!duplicated(extractdomain[,1]),1],collapse = ",")
}
colnames(domain2all)<-c("Domain_id","Name","Seqs_Num","Seqs")
domain2all<-domain2all[-c((length(levels(domain_all))+1):nrow(domain2all)),]
domain2all$Seqs_Num<-as.numeric(domain2all$Seqs_Num)

q2d <- function(data, dif){
  qnum<-c()
  for (i in 1:nrow(dif)) {
    if(dif[i,1] %in% data[,1]){
      qnum <- c(qnum,which(dif[i,1]==data[,1]))
    }
  }
  return(data[qnum,])
}

d2q <- function(query2domain){
  domain_dif<-as.factor(query2domain$Domain_id)
  domain2query<-query2domain[,1:4]
  for (i in 1:length(levels(domain_dif))) {
    extractdomain<-query2domain[which(query2domain$Domain_id==levels(domain_dif)[i]),]
    domain2query[i,1]<-levels(domain_dif)[i]
    domain2query[i,2]<-extractdomain$Name[1]
    domain2query[i,3]<-length(extractdomain[!duplicated(extractdomain[,1]),1])
    domain2query[i,4]<-str_c(extractdomain[!duplicated(extractdomain[,1]),1],collapse = ", ")
  }
  colnames(domain2query)<-c("Domain_id","Name","Seqs_Num","Seqs")
  domain2query<-domain2query[-c((length(levels(domain_dif))+1):nrow(domain2query)),]
  domain2query$Seqs_Num<-as.numeric(domain2query$Seqs_Num)
  return(domain2query)
}

#Enrichment
Enrichment <- function(x,y,difnum,allnum){
  all2query <- semi_join(x,y,by="Domain_id")
  myquery <- data.frame(y[,1:4],rep(difnum,nrow(y)),stringsAsFactors = FALSE,check.names = FALSE)
  myall <- data.frame(all2query[,c(1,3,4)],rep(allnum,nrow(y)),stringsAsFactors = FALSE,check.names = FALSE)
  myresult <- merge(myquery,myall,by="Domain_id",all.x = T)
  myresult <- within(myresult,{
    testper <- round(myresult[,3]/myresult[,5],6)
  })
  myresult <- within(myresult,{
    refper <- round(myresult[,6]/myresult[,8],6)
  })
  myresult <- within(myresult,{
    ou <- apply(myresult,1,function(x){if(x[9]>=x[10]){return("over")}else{return("under")}})
  })
  myresult <- data.frame(myresult[,1:2],myresult[,c(3,5)],myresult[,c(6,8)],myresult$testper,myresult$refper,myresult[,4],
                         myresult[,7],myresult$ou,stringsAsFactors = FALSE,check.names = FALSE)
  names(myresult) <- c("Domain_id","Domain_Name","Test","TestAll","Ref","RefAll","Test_per","Ref_per","Test_Seq",
                       "Ref_Seq","Over_Under")
  myresult$p.value <- phyper(myresult$Test-1,myresult$Ref, myresult$RefAll-myresult$Ref,myresult$TestAll,lower.tail = FALSE)
  myresult$FDR <-p.adjust(myresult$p.value,method="fdr",n=length(myresult$p.value))
  myresult$richFactor <- myresult$Test/myresult$Ref
  myresult <- arrange(myresult, p.value)
  myresult <- arrange(myresult, Over_Under)
  return(myresult)
}

#画TopDomainStat
tms <- function(TopDomainStat,pa){
  TopDomainStat <- domain2query
  data <- head(TopDomainStat,20)
  data <- data.frame(data,type = rep("Domain Analysis",nrow(data)),stringsAsFactors = F)
  data$Domain_id <- factor(data$Domain_id,levels = data$Domain_id[nrow(data):1])
  motif_num <- nrow(data)
  p <- ggplot(data, aes(x = Domain_id, y = Seqs_Num)) +
    geom_bar(stat = "identity", fill = "#473C8B", width = 0.7) +
    labs(x = "Domain Name(Top 20)", y = "The number of Proteins") +
    theme_bw() +
    coord_flip() +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      axis.line.x = element_line(size = 0.5),
      axis.line.y = element_line(size = 0.5),
      axis.text.x = element_text(size = 10, vjust = 0,hjust = 1),
      axis.title.x=element_text(size = 13,vjust = -1), 
      strip.text = element_text(size = 12),
      axis.title.y=element_text(size = 13),
      plot.margin = unit(c(1.5,2,1.5,2),"lines"),
    ) +
    scale_y_continuous(expand = c(0, 0),limits = c(0,max(data$Seqs_Num)*1.1)) +
    scale_x_discrete(labels = data$Name[nrow(data):1]) + 
    geom_text(aes(label = data$Seqs_Num, vjust = 0.4, hjust = -0.3),size=5) +
    facet_grid(cols = vars(type), scales = "free", space = "free")
  png(filename = paste0(pa,"/TopDomainStat.png"),width = 22,height = 20,units = "cm",res=600)
  pdf(file=paste0(pa,"/TopDomainStat.pdf"),width=10,height=8)
  print(p)
  dev.off()
  print(p)
  dev.off()
}

domain_enrich <- function(data,pa){
  Enrich <- subset(data, data$Over_Under == "over",select = names(data))
  Enrich <- Enrich[order(Enrich$p.value),]
  Enrich <- head(Enrich,20)
  Enrich <- Enrich[order(Enrich$richFactor),]
  Enrich$Domain_id <- factor(Enrich$Domain_id, levels=(unique(Enrich$Domain_id)))
  Enrich$type <- rep("Domain Enrichment",nrow(Enrich))
  
  png(filename = paste0(pa,"/Domain_Enrichment.png"),width = 22,height = 20,units = "cm",res = 600)
  pdf(file = paste0(pa,"/Domain_Enrichment.pdf"),width = 9,height = 10)
if(max(Enrich$Test)<50){
  p <- ggplot(data = Enrich,aes(x = richFactor,y = Domain_id)) +
    geom_point(aes(size=Test,color=-1*log10(p.value))) +
    scale_colour_gradient(low="green",high="red") + 
    labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor",y="Domain Name(Top 20)") +
    theme_bw()+
    scale_y_discrete(labels = Enrich$Domain_Name)+
    facet_grid(cols = vars(type), scales = "free", space = "free")
    p <- p + scale_size_area(
    limits = c(0,(ceiling(max(Enrich$Test)/10))*10),
    breaks = seq(0,(ceiling(max(Enrich$Test)/10))*10,5),##点大小的设定
    labels = seq(0,(ceiling(max(Enrich$Test)/10))*10,5)
  )
}else if (max(Enrich$Test)<200){
  p <- ggplot(data = Enrich,aes(x = richFactor,y = Domain_id)) +
    geom_point(aes(size=Test,color=-1*log10(p.value))) +
    scale_colour_gradient(low="green",high="red") + 
    labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor",y="Domain Name(Top 20)") +
    theme_bw()+
    scale_y_discrete(labels = Enrich$Domain_Name)+
    facet_grid(cols = vars(type), scales = "free", space = "free")
  p <- p + scale_size_area(
    limits = c(0,(ceiling(max(Enrich$Test)/10))*10),
    breaks = seq(0,(ceiling(max(Enrich$Test)/10))*10,20),#protein number 图例个数设置
    labels = seq(0,(ceiling(max(Enrich$Test)/10))*10,20)
  )
}else if (max(Enrich$Test)<800){
  p <- ggplot(data = Enrich,aes(x = richFactor,y = Domain_id)) +
    geom_point(aes(size=Test,color=-1*log10(p.value))) +
    scale_colour_gradient(low="green",high="red") + 
    labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor",y="Domain Name(Top 20)") +
    theme_bw()+
    scale_y_discrete(labels = Enrich$Domain_Name)+
    facet_grid(cols = vars(type), scales = "free", space = "free")
  p <- p + scale_size_area(
    limits = c(0,(ceiling(max(Enrich$Test)/10))*10),
    breaks = seq(0,(ceiling(max(Enrich$Test)/10))*10,50),#protein number 图例个数设置
    labels = seq(0,(ceiling(max(Enrich$Test)/10))*10,50)
  )
}else{
  p <- ggplot(data = Enrich,aes(x = richFactor,y = Domain_id)) +
    geom_point(aes(size=Test,color=-1*log10(p.value))) +
    scale_colour_gradient(low="green",high="red") + 
    labs(color=expression(-log[10](p.value)),size="Protein number",x="Rich factor",y="Domain Name(Top 20)") +
    theme_bw()+
    scale_y_discrete(labels = Enrich$Domain_Name)+
    facet_grid(cols = vars(type), scales = "free", space = "free") 
  p <- p + scale_size_area(
    limits = c(0,(ceiling(max(Enrich$Test)/10))*10),
    breaks = seq(0,(ceiling(max(Enrich$Test)/10))*10,200),#protein number 图例个数设置
    labels = seq(0,(ceiling(max(Enrich$Test)/10))*10,200)
  )
}
  print(p)
  dev.off()
  print(p)
  dev.off()
}

alllist <- read.table("all_list.txt",header = FALSE,sep = '\t',fill = TRUE,quote = "",
                      stringsAsFactors = FALSE,check.names = TRUE)
resultdir <- list.dirs(getwd(),full.names = TRUE,recursive = FALSE) 
for (difdir in resultdir) {
  print(difdir)
  if(file.exists(paste0(difdir,"/diff_list.txt"))){
    diflist <- read.table(paste0(difdir,"/diff_list.txt"),header = FALSE,sep = '\t',fill = TRUE,quote = "",stringsAsFactors = FALSE,check.names = TRUE)
    if(!dir.exists(paste0(difdir,"/domain"))){
      dir.create(paste0(difdir,"/domain"))
    }
    query2domain <- q2d(data = data, dif = diflist)
    domain2query <- d2q(query2domain = query2domain)
    domain2query <- domain2query[order(-domain2query$Seqs_Num),]
    tms(domain2query,paste0(difdir,"/domain"))
    em <- Enrichment(x=domain2all,y=domain2query,nrow(diflist),nrow(alllist))
    domain_enrich(em, paste0(difdir,"/domain"))
    row_num <- nrow(filter(em, p.value < 0.05 & Over_Under == "over"))
    names(em)[12] <- "P value"
    wb <- createWorkbook()
    modifyBaseFont(wb, fontName = "Arial", fontSize = 10.5)
    addWorksheet(wb, sheetName = "query2domain")
    addWorksheet(wb, sheetName = "domain2query")
    header_style <- createStyle(textDecoration = "bold", halign = "left")
    addStyle(wb, sheet = "query2domain", rows = 1, cols = 1:ncol(query2domain), style = header_style)
    addStyle(wb, sheet = "domain2query", rows = 1, cols = 1:ncol(domain2query), style = header_style)
    setColWidths(wb, sheet = "query2domain", cols = 1, widths = 11)
    setColWidths(wb, sheet = "query2domain", cols = 3, widths = 56)
    setColWidths(wb, sheet = "domain2query", cols = 2, widths = 50)
    writeData(wb, sheet = "query2domain", x = query2domain)
    writeData(wb, sheet = "domain2query", x = domain2query)
    addWorksheet(wb, sheetName = "Enrichment")
    addStyle(wb, sheet = "Enrichment", rows = 1, cols = 1:ncol(em), style = header_style)
    setColWidths(wb, sheet = "Enrichment", cols = 2, widths = 55)
    setColWidths(wb, sheet = "Enrichment", cols = 11, widths = 10)
    if (row_num > 0){
      addStyle(wb, sheet = "Enrichment", style = createStyle(fgFill="yellow"), rows = 2:(row_num + 1), cols = c(2,11,12), gridExpand = T)
    }
    writeData(wb, sheet = "Enrichment", x = em)
    saveWorkbook(wb, paste0(difdir,"/domain/Domain.xlsx"), overwrite = T)
  }
}
