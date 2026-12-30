#li 07.01 更新了network边界和所有pdf的画布控制
# 07.01 16s Heatmap横纵反了
# 07.02 取消keggud参数，由lenth(tab)自动判断是否需要分上下调下载map
# 07.05 修复差异物数量为1时报错的bug,并输出备注
# 07.10 network固定layout
# 07.10 当差异物总数大于5000时，只输出备注，不出corplot
# 07.22 16s报告文件中示例散点图的代谢物与菌群名称反了
# 08.20 log.txt增加输出abso
# 08.20 自动处理修饰蛋白组学PCA feature
# 08.20 只对转录-代谢network卡p<0.01
# 08.25 allko中一差异物对应两个C号时，map上色
# 09.03 修改脂质PCA数据提取函数、WGCNA数据提取函数
# 09.07 相关性表单title bug修改
# 09.17 靶向代谢相关联合bug修改
#1: PCA部分把原来的ID匹配方式^***\\W 改为^***$
#2: PCA部分删除QC列的去掉了，可以不用删
#20210223 新增tab1,tab2,可以根据info.xlsx的不同groupvs信息进行分析
options(warn = -1)
suppressMessages(library(openxlsx))
suppressMessages(library(RMySQL))
suppressMessages(library(tidyr))
suppressMessages(library(dplyr))
suppressMessages(library(stringr))
suppressMessages(library(corrplot))
suppressMessages(library(psych))
suppressMessages(library(gplots))
suppressMessages(library(pheatmap))
suppressMessages(library(reshape2))
suppressMessages(library(igraph))
suppressMessages(library(Rgraphviz))
suppressMessages(library(RBGL))
suppressMessages(library(ggplot2))
suppressMessages(library(VennDiagram))
suppressMessages(library(httr))
suppressMessages(library(readr))
suppressMessages(library(rvest))
suppressMessages(library(magrittr))
suppressMessages(library(downloader))
suppressMessages(library(RCurl))
suppressMessages(library(getopt))
options(stringsAsFactors = F)

spec <- matrix(
  c("path", "s", 1, "character", "路径",
    "project1", "a", 1, "character", "其他组学类型",
    "project2", "b", 1, "character", "代谢组学类型",
    "rDNA_method", "m", 2, "character", "16s差异筛选方法",
    "correlation", "c", 2, "character", "是否进行相关性分析",
    "kegg", "k", 2, "character", "是否进行KEGG分析",
    # "keggupdown", "ud", 2, "character", "KEGG是否区分上下调",
    "O2PLS", "o", 2, "character", "是否进行O2PLS数据提取",
    "PCA", "p", 2, "character", "是否进行PCA数据提取",
    "protein_log2_method", "l", 2, "character", "蛋白PCA数据是否取log2",
    "WGCNA", "w", 2, "character", "脂质联合是否做WGCNA"),
  byrow = T, ncol = 5)
opt <- getopt(spec=spec)

project1 <- opt$project1
project2 <- opt$project2
rDNA_method <- ifelse(!is.null(opt$rDNA_method), "l", "t")
Cor <- ifelse(is.null(opt$correlation), "n", "y")
Kegg <- ifelse(is.null(opt$kegg), "n", "y")
# KeggUD <- ifelse(is.null(opt$keggupdown), "n", "y")
O2PLS <- ifelse(is.null(opt$O2PLS), "n", "y")
PCA <- ifelse(is.null(opt$PCA), "n", "y")
pcaLog2 <- ifelse(is.null(opt$plog), "n", "y")
WGCNA <- ifelse(is.null(opt$WGCNA), "n", "y")

#project1<-"pro"
#project2<-"nt"
#rDNA_method <-"t"
#Cor <-  "y"
#Kegg <- "y"
#PCA <-"y"
#O2PLS <-"n"
#pcaLog2 <-"n"
#WGCNA <-"n"


setwd(opt$path)

data_tab.fun <- function(Data, Tab, Sample){
  Data[,2:ncol(Data)] <- as.data.frame(lapply(Data[,2:ncol(Data)], as.numeric))
  data_tab <- c(1:nrow(Data))
  repeated <- c()
  for(j in 1:length(Tab)){
    data_tab <- data.frame(data_tab, Data[, colnames(Data) %in% Sample$sample[Sample$group %in% Tab[j]]], check.names = F)
    repeated <- c(repeated, length(Sample$sample[Sample$group %in% Tab[j]]))
  }
  data_tab[, 1] <- Data[,1]
  colnames(data_tab) <- c("Diff", paste0(rep(Tab, repeated), "-", sequence(repeated)))
  data_tab <- data_tab[!apply(data_tab[,2:ncol(data_tab)], 1, function(x) sum(is.na(x))) == sum(repeated),] # 删除全空的行
  result <- list(data_tab, repeated)
  return(result)
}

# 通道值过滤
channelFilter <- function(Data, Sample){
  Data[Data == 0] <- NA
  Tab <- na.omit(Sample$group) %>% unique()
  
  Data_tmp <- Data[,1]
  Replicated <- c()
  for (j in 1:length(Tab)) {
    Replicated <- c(Replicated, sum(colnames(Data) %in% Sample$sample[Sample$group %in% Tab[j]]))
    Data_tmp <- data.frame(Data_tmp, Data[, colnames(Data) %in% Sample$sample[Sample$group %in% Tab[j]]],
                           stringsAsFactors = FALSE, check.names = FALSE)
  }
  tmp <- Data_tmp
  k <- 1
  for(m in 1:nrow(Data_tmp)){
    Na <- c()
    for(j in 1:length(Tab)){
      Na <- c(Na, sum(is.na(Data_tmp[m, colnames(Data_tmp) %in% Sample$sample[Sample$group %in% Tab[j]]])))
    }
    if(all(Na < Replicated/2)){
      tmp[k,] <- Data_tmp[m,]
      k <- k+1
    }
  }
  result <- tmp[1:(k-1),]
  colnames(result) <- c("ID", paste0(rep(Tab, Replicated), "-", sequence(Replicated)))
  Line1 <- c("group", rep(Tab, Replicated))
  result <- rbind(Line1, result)
  return(result)
}

# 非靶代谢dele-iso PCA
M.ExtractNor <- function(FilePath, Sample=pca_sample2){
  Data <- read.csv(FilePath, check.names = F)
  Data <- subset(Data, Data$name != "")
  Tab <- na.omit(Sample$group) %>% unique()
  Sam <- c(1:nrow(Data))
  Replicated <- c()
  for (j in 1:length(Tab)) {
    Replicated <- c(Replicated, sum(colnames(Data) %in% Sample$sample[Sample$group %in% Tab[j]]))
    Sam <- data.frame(Sam, Data[, colnames(Data) %in% Sample$sample[Sample$group %in% Tab[j]]],
                      stringsAsFactors = FALSE, check.names = FALSE)
  }
  Sam <- data.frame(lapply(Sam[,2:ncol(Sam)], as.numeric), row.names = Sam$name, check.names = FALSE)
  # dat <- channelFilter(Data = Sam)  # 过滤通道值
  # Normalization by sum
  Sum <- apply(Sam,2,sum,na.rm = TRUE) 
  for (m in 1:length(Sam[1,])){
    Sam[,m] <- Sam[,m]/Sum[m]*1000
  }
  NORM <- cbind(ID=Data$name, Sam)
  if(grepl("pos", FilePath)){
    ion <- "pos"
  }else if(grepl("neg", FilePath)){
    ion <- "neg"
  }
  NORM$ID <- paste(ion, NORM$ID, sep = "_")
  colnames(NORM) <- c("ID", paste0(rep(Tab, Replicated), "-", sequence(Replicated)))
  Line1 <- c("group", rep(Tab, Replicated))
  # NORM <- rbind(Line1, NORM)
  return(list(NORM, Line1))
}
print("1")
# Correlation Methods
if(Cor == "y"){
  con <- dbConnect(MySQL(),
                   host = '192.168.132.243',
                   username = 'root',
                   password = 'Apt2022@',
                   dbname = 'Omics_Combination')
  dbSendQuery(con,'SET NAMES gbk')
  COR_methods <- dbGetQuery(con, "select * from COR_methods;")
  COR_methods <- COR_methods %>% data.frame(row.names = 1, check.names = F)
  # COR_methods$name <- iconv(database$name,"WINDOWS-1252","UTF-8")
  dbDisconnect(con)  # 断开数据库的连接
  adjust <- "fdr"
  # adjust <- "none"
  col <- colorRampPalette(c("#053061", "#2166AC","#4393C3", "#92C5DE", "#D1E5F0",
                            "#FFFFFF", "#FDDBC7","#F4A582", "#D6604D", "#B2182B","#67001F"))
  # Network:为node与edge设置虚拟degree与abs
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
  print("2")
  # network画图函数
  NetworkFun <- function(path, graph, nodesnum, nchar, picname, Proj){
    set.seed(1)
    if(Proj == "16s"){
      nodes.col <- c("#009999", "#66CC00")
      nodes.shape <- c("square", "circle")
    }else{
      nodes.col <- c("#cc0033", "#006666")
      nodes.shape <- c("circle", "circle")
    }
    egdes.col <- c("#fa0000", "#0000fa")
    Degree <- virtual_DE(x=igraph::degree(graph), Type = "D")
    ABS <- virtual_DE(x=E(graph)$ABS, Type = "A")
    
    l <- layout.fruchterman.reingold(graph)
    V(graph)$color <- nodes.col[V(graph)$numb]
    V(graph)$size <- Degree$Virtual
    V(graph)$label.cex <- 0.8
    V(graph)$frame.color <- NA
    V(graph)$shape <- nodes.shape[V(graph)$numb]
    V(graph)$label.color <- "black"
    V(graph)$label.dist <- 0 # 标签与顶点中心的距离
    V(graph)$label.degree <- -pi/2 # 标签相对于顶点的位置(0,pi,pi/2,-pi/2)
    V(graph)$label.family <- "sans"
    E(graph)$width <- ABS$Virtual
    if(grepl("subNetwork", picname)) E(graph)$width <- ABS$Virtual * 2
    E(graph)$color <- egdes.col[E(graph)$numb]
    
    if(nodesnum < 20){
      wd <- 18
      ht <- 15
    }else if(nodesnum < 40){
      wd <- 28
      ht <- 25
    }else{
      wd <- 40
      ht <- 38
    }
    wd <- wd + nchar * 0.1
    png(paste0(path, picname, ".png"), width = wd, height = ht, units = "cm", res = 300)
    par(mar=c(.1,.1,.1,.1), cex = 1)
    plot.igraph(graph, layout=l, xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1))
    dev.off()
    
    pdf(paste0(path, picname, ".pdf"), width = wd/2.54, height = ht/2.54)
    par(mar=c(.1,.1,.1,.1), cex = 1)
    plot.igraph(graph, layout=l, xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1))
    dev.off()
    while (!is.null(dev.list()))  dev.off()
  }
}
print("3")
if(Kegg == "y"){
  get_pic <- function(url, pathway_id){
    pic <- try(read_html(url) %>% html_nodes("img") %>% extract2(2) %>% html_attr("src"), silent = T)
    error <- 1
    while (class(pic) == "try-error"){
      if (error > 20){
        stop(paste0(url, " read_html error !!!"))
      }
      Sys.sleep(2)
      pic <- try(read_html(url) %>% html_nodes("img") %>% extract2(2) %>% html_attr("src"), silent = T)
      error <- error + 1
    }
    
    info <- try(download(paste0("https://www.kegg.jp", pic), paste0(KeggMapPath, pathway_id, ".png"), mode = "wb"), silent = T)
    error <- 1
    while (class(info) == "try-error"){
      if (error > 20){
        stop(paste0(url, " download error !!!"))
      }
      Sys.sleep(2)
      info <- try(download(paste0("https://www.kegg.jp", pic), paste0(KeggMapPath, pathway_id, ".png"), mode = "wget"), silent = T)
      error <- error + 1
    }
  }
  
  # kegg map num #
  keggcheck <- data.frame(group = 1, promise = 1, respond = 1)
}
print("4")
Folders <- list.dirs(recursive = T)
if(any(grepl("map$", Folders))) Folders <- Folders[-grep("map$", Folders)]
if(any(grepl("DEG_pathway$", Folders))) Folders <- Folders[-grep("DEG_pathway$", Folders)]

groups <- read.xlsx("info.xlsx", sheet = "groups")
group0 <- groups$com
write.table(gsub("\\|", "_", group0), "folders.txt", col.names = F, row.names = F, sep = "\t", quote = F)
group1 <- groups$other # group_16s
group2 <- groups$meta # group_metabolite
sample1 <- read.xlsx("info.xlsx", sheet = "other")
if("pcagroup" %in% colnames(sample1)){
  pca_sample1 <- dplyr::select(sample1, "sample", "group" = "pcagroup")
  sample1 <- dplyr::select(sample1, -"pcagroup")
}
inputname1 <- sample1
sample2 <- read.xlsx("info.xlsx", sheet = "meta")
if("pcagroup" %in% colnames(sample2)){
  pca_sample2 <- dplyr::select(sample2, "sample", "group" = "pcagroup")
  sample2 <- dplyr::select(sample2, -"pcagroup")
}
newname <- sample2
Name <- melt(newname, id = colnames(newname)[1])
inputname2 <-  dplyr::select(Name, colnames(Name)[1], group=value) %>% filter(group != "")

print("5")
for(i in 1:nrow(groups)){
  print(paste0(i, ".", group0[i]))
print(nrow(groups))
  tab <- unlist(strsplit(group0[i], "_vs_|\\|", perl = TRUE))
  tab1 <- unlist(strsplit(group1[i], "_vs_|\\|", perl = TRUE))
  tab2 <- unlist(strsplit(group2[i], "_vs_|\\|", perl = TRUE))

  if(length(tab) > 2){
    folder0 <- gsub("\\|", "_", group0[i])
    folder1 <- gsub("\\|", "_", group1[i]) # 考虑蛋白、转录文件夹的不同
    folder2 <- gsub("\\|", "_", group2[i])
  }else{
    folder0 <- group0[i]
    folder1 <- group1[i]
    folder2 <- group2[i]
  }
  dir.create(folder0)
  bg_folder0 <- paste0("报告及附件/", folder0)
  dir.create(bg_folder0, recursive = T)
###################################################others项目处理#################################################    
print(paste0("tab1(other groupvs名)为",tab1))
  if(project1 == "16s"){
    omic1 <- "16s"
    adjust <- "none"
    folders1 <- Folders[grep("16s", Folders)]
    File1 <- list.files(folders1, full.names = T)
    if(rDNA_method == "l"){
      dataFile1 <- File1[grep(paste0("/", group1[i], ".txt"), File1)]
      diffFile1 <- File1[grep(paste0("/", group1[i], ".res$"), File1)]
     #print(File1)
     #print(dataFile1)
     #print(diffFile1) 
      # data1:genus
      genus <- read.csv(dataFile1, sep = "\t", quote = "", check.names = F, header = F, row.names = 1) %>% t() %>% data.frame() %>% filter(SampleID != "Group")
      genus[, 2:ncol(genus)] <- as.data.frame(lapply(genus[, 2:ncol(genus)], as.numeric), check.names = FALSE)
      ## 整理成与lefse第一列格式相同
      genus$SampleID <- gsub("\\|", "\\.", genus$SampleID)
      genus$SampleID <- gsub("\\[|\\]|-", "_", genus$SampleID)
      genus$SampleID <- gsub(" ", "", genus$SampleID)
      lineSum <- rowSums(genus[,2:ncol(genus)], na.rm = T, dims = 1)
      genus <- genus[lineSum != 0,]
      
      # diffdata
      lefse <- read.csv(diffFile1, header = F, sep = "\t", quote = "", check.names = F)
      colnames(lefse) <- c("SampleID","log10MEAN","Group","LDA","p-value")
      lefse$SampleID <- gsub(" ", "", lefse$SampleID)
      ## Group非空==>log10MEAN/LDA/p-value非空
      lefse <- lefse[lefse$Group != "",]
      print("a")
      # merge
print(head(lefse))
print(head(genus))
      data1 <- left_join(lefse, genus, by = "SampleID")
      data1 <- separate(data1, SampleID, c("k","p","c","o","f","g","s"), sep = "\\.")
      data1$g <- str_remove(data1$g, "g__")
      data1[data1 == ""] <- NA
      write.xlsx(data1, paste0(folder0, "/checkFile_16s.xlsx"))
      data1_final <- data1[!is.na(data1$g)&is.na(data1$s),] %>% select(-c(1:5, 7:11))
            print("b")

      # 判断差异均属里是否有Other
      lefse_tmp <- separate(lefse, SampleID, c("k","p","c","o","f","g","s"), sep = "\\.")
      lefse_tmp <- lefse_tmp[!is.na(lefse_tmp$g)&is.na(lefse_tmp$s),]
      if("Other" %in% lefse_tmp$g){
        genus_tmp <- separate(genus, SampleID, c("k","p","c","o","f","g","s"), sep = "\\.")
        genus_tmp <- genus_tmp[!is.na(genus_tmp$g)&is.na(genus_tmp$s),]
        Other_Sum <- colSums(genus_tmp[genus_tmp$g == "Other", 8:ncol(genus_tmp)], na.rm = T)
        data1_final <- data1_final[data1_final$g != "Other",]
        data1_final[nrow(data1_final)+1,] <- c("Others", Other_Sum)
      }
      data1_final$g <- gsub('^_|_$', '', data1_final$g)
    }else{
                  print("c")
      dataFile1 <- File1[grep(paste0(group1[i], "/t-test.csv"), File1)]
      diffFile1 <- File1[grep("Genus.csv", File1)][1]
      # data1:genus
      genus <- read.csv(diffFile1, sep = ",", check.names = F)
            print("genus-1")
             print(head(genus))

      colnames(genus)[1] <- "Genus"
      genus[,1] <- gsub("^ (g__)?|\\[|\\]", "", genus[,1])
      print("genus-2")
             print(head(genus))

            print("d")      
      # diffdata
      ttest <- read.csv(dataFile1, sep = ",", check.names = F)
      print("ttest-1")
      print(ttest)
      ttest <- ttest[ttest$`Pvalue` < 0.05,]
      print("ttest-2")
      print(ttest)

                  print("e")
      ttest[,1] <- gsub("^(g__)?|\\[|\\]", "", ttest[,1])
      print("ttest-3")
      print(ttest)
      if("Other" %in% ttest[,1]) ttest[,1] <- gsub("Other", "Others", ttest[,1])
      # merge
                  print("f")
       print(head(ttest))
       print(head(genus))
      data1_final <- left_join(ttest, genus, by = "Genus")
      data1_final$g <- gsub('^_|_$', '', data1_final$g)
                  print("g")
    }
  }else if(project1 == "pro"){
    print("6")
    omic1 <-"Proteins"
print(tab)
    if(length(tab) > 2) folder1 <- paste0(folder1, "_oneway")
    
    folders1 <- Folders[grep("蛋白", Folders)]
print(folders1)
    File1 <- list.files(folders1, full.names = T)
    if(any(grepl("~$", File1, fixed = T))) File1 <- File1[-grep("~$", File1, fixed = T)]
    if(Cor == "y") CorFile1 <- File1[grep(paste0("/", folder1, "/CLUSTER/cluster.txt"), File1, ignore.case = T)]
print(File1)
    if(Kegg == "y"){
      KeggPath <- paste0(bg_folder0, "/Pathway/")
      dir.create(KeggPath)
      
      allko <- File1[grep("all\\.ko$", File1)]
      if(length(allko) == 0){
        print("No all.ko")
      }else if(length(allko) > 1){
        allko <- allko[1]
      }
      map2query1 <- File1[grep(paste0("/",folder1, "/kegg/map2query.txt"), File1)]
      Enrich_file1 <- File1[grep(paste0("/",folder1, "/kegg/Enrichment.txt"), File1)]
      
      file.copy(allko, folder0, overwrite = T)
print(map2query1)
      file.copy(map2query1, paste0(folder0, "/map2query_P.txt"), overwrite = T)
      file.copy(Enrich_file1, paste0(folder0, "/Enrichment_P.txt"), overwrite = T)
      
      if(length(tab) == 2){
        print(folder1)
        AnnoFiles <- File1[grep(paste0(folder1, "/1.txt$"), File1)]
print(AnnoFiles)
        if(any(grepl("txt$", AnnoFiles))){
          AnnoFile <- AnnoFiles[grep(paste0("/",folder1, "/1.txt"), AnnoFiles)]
          Anno <- read.table(AnnoFile, header = T, sep = "\t", quote = "", check.names = F)
        }else if(any(grepl("xlsx$", AnnoFiles))){
          AnnoFile <- AnnoFiles[grep(paste0("/",folder1, "/Annotation.xlsx$"), AnnoFiles)]
          Anno <- read.xlsx(AnnoFile)
        }else print(paste0(folder0, "没有Annotation文件"))
 
        if(!is.numeric(Anno[,grep("\\/", colnames(Anno))])){ # labelfree
          PRO_up <- Anno[Anno[,grep("\\/", colnames(Anno))] == "up",][,1]
          PRO_down <- Anno[Anno[,grep("\\/", colnames(Anno))] == "down",][,1]
          Anno_uniq <- Anno[Anno[, grep("p value", colnames(Anno))] != "-",]
          Anno_uniq$fc <- as.numeric(Anno_uniq[,grep("\\/", colnames(Anno))])
          PRO_up <- c(PRO_up, Anno_uniq[Anno_uniq$fc > 1, 1])
          PRO_down <- c(PRO_down, Anno_uniq[Anno_uniq$fc < 1, 1])
        }else{
          PRO_up <- Anno[Anno[,grep("\\/", colnames(Anno))] > 1, 1]
          PRO_down <- Anno[Anno[,grep("\\/", colnames(Anno))] < 1, 1]
        }
        write.table(PRO_up, paste0(folder0, "/", "up_list.txt"), sep = "\t", col.names = F, row.names = F, quote = F)
        write.table(PRO_down, paste0(folder0, "/", "down_list.txt"), sep = "\t", col.names = F, row.names = F, quote = F)
        
        write.table(PRO_up, paste0(folder0, "/", group0[i], "_pro_up.txt"), sep = "\t", col.names = F, row.names = F, quote = F)
        write.table(PRO_down, paste0(folder0, "/", group0[i], "_pro_down.txt"), sep = "\t", col.names = F, row.names = F, quote = F)
      }
    }
  }else if(project1 == "trans"){
    omic1 <- "Transcript"
    folders1 <- Folders[grep("转录", Folders)]
    File1 <- list.files(folders1, full.names = T)
    if(any(grepl("~$", File1, fixed = T))) File1 <- File1[-grep("~$", File1, fixed = T)]
    if(Cor == "y") CorFile1 <- File1[grep(paste0(folder1, "/DEG_cluster/cluster.txt"), File1)]
    if(Kegg == "y"){
      KeggPath <- paste0(bg_folder0, "/Pathway/")
      dir.create(KeggPath)
      
      KEGG_annotFile <- File1[grep("Allgene_pathway.xls", File1)] # 转录默认出Allgene_pathway.xls
      if(length(KEGG_annotFile) == 0){
        if(any(grepl(".KEGG.annot$", File1))){ # 转录有时候只有xxx.KEGG.annot，没有Allgene_pathway.xls
          KEGG_annotFile <- File1[grep(".KEGG.annot$", File1)]
        }else print("No annotation file")
      }
      
      if(length(KEGG_annotFile) != 1){
        KEGG_annotFile <- KEGG_annotFile[1]
      }
      
      KEGG_annot <- read.table(KEGG_annotFile, header = T, sep = "\t", quote = "")
      allko <- KEGG_annot[,1:2]
      write.table(allko, paste0(folder0, "/all.ko"), sep = "\t", quote = F, col.names = F, row.names = F)
      Enrich_file1 <- File1[grep(paste0(folder1, ".DEG_KEGG_enriched_result.xls"), File1)]
      map2query1 <- Enrich_file1
      file.copy(Enrich_file1, paste0(folder0, "/TransKEGG.xls"))
      if(length(tab) == 2){
        upFile1 <- File1[grep(paste0(folder1, ".DEG_up.xls"), File1)]
        downFile1 <- File1[grep(paste0(folder1, ".DEG_down.xls"), File1)]
        TRANS_up <- read.table(upFile1, header = T, sep = "\t", quote = "")[,1]
        TRANS_down <- read.table(downFile1, header = T, sep = "\t", quote = "")[,1]
        write.table(TRANS_up, paste0(folder0, "/", "up_list.txt"), sep = "\t", quote = F, col.names = F, row.names = F)
        write.table(TRANS_down, paste0(folder0, "/", "down_list.txt"), sep = "\t", quote = F, col.names = F, row.names = F)
        write.table(TRANS_up, paste0(folder0, "/", group0[i], "_trans_up.txt"), sep = "\t", quote = F, col.names = F, row.names = F)
        write.table(TRANS_down, paste0(folder0, "/", group0[i], "_trans_down.txt"), sep = "\t", quote = F, col.names = F, row.names = F)
      }
    }
  }
  print("7")
#print(CorFile1)
print(tab1)
print(CorFile1)
  if(exists("CorFile1")){data1_final <- read.table(CorFile1, header = T, sep = "\t", quote = "", check.names = F)}
#读取代谢文件，tab1为other的tab
print("7-1")
  if(exists("data1_final")){
print(tab1)
print(colnames(data1_final))
print(inputname1)    
tmp1 <- data_tab.fun(Data = data1_final, Tab = tab1, Sample = inputname1)
    data_tab1 <- tmp1[[1]]; repeated1 <- tmp1[[2]]
    write.table(data_tab1, paste0(folder0, "/The_other_omics.txt"), sep = "\t", quote = F, row.names = F)
  }
print("7-2")
###################################################代谢#################################################    
  # project2:meta
  
    folders2 <- Folders[grep("代谢", Folders)]
    if(any(grepl("统计分析", folders2))) folders2 <- folders2[-grep("统计分析", folders2)]
    File2 <- list.files(folders2, full.names = T)
    if(any(grepl("~$", File2, fixed = T))) File2 <- File2[-grep("~$", File2, fixed = T)]
    dataPath2 <- folders2[grep(paste0("/", folder2, "$"), folders2)]
    omic2 <- "Metabolites"
    if(Cor == "y"){
      abso <- "TRUE"
      if(project2 == "nt"){
          CorFile21 <- File2[grep(paste0("/", folder2, "/Cluster-neg/cluster.txt"), File2)]
          CorFile22 <- File2[grep(paste0("/", folder2, "/Cluster-pos/cluster.txt"), File2)]
        data21 <- read.table(CorFile21, sep = "\t", quote = "", check.names = F, header = T)
        data22 <- read.table(CorFile22, sep = "\t", quote = "", check.names = F, header = T)
        data2 <- rbind(data21,data22)
        data2 <- data2[!duplicated(data2$ID),]
      }else if(project2 == "t"){
        CorFile2 <- File2[grep("附件1.*结果", File2)]
        data2 <- read.xlsx(CorFile2, sheet = group2[i])
        data2 <- data2[!is.na(data2$`p-value`),]
        data2 <- data2[data2$`p-value` < 0.05,]
        if(any(grepl("Total.*", data2[,1]))) data2 <- data2[-grep("Total.*", data2[,1]),]
        
        # 判断靶向数据是否是绝对定量
        if(grepl("脂肪酸", CorFile2)){
          abso = TRUE
        }else{
          dat <- read.xlsx(CorFile2)
          if(is.na(dat$`Analyte.Retention.Time(min)`[nrow(dat)])) abso = TRUE
        }
      }else if(project2 == "l"){
        omic2 <- "LipidIon"
        CorFile2 <- paste0(dataPath2, "/diff.txt")
        data2 <- read.table(CorFile2, sep = "\t", header = T, quote = "", check.names = F)
        data2$LipidIon <- paste0(rownames(data2), "_", data2$LipidIon)
      }
      tmp2 <- data_tab.fun(Data = data2, Tab = tab2, Sample = inputname2)
      data_tab2 <- tmp2[[1]]; repeated2 <- tmp2[[2]]
      
      write.table(data_tab2, paste0(folder0, "/Metabolites.txt"), sep = "\t", quote = F, row.names = F)
    }
    print("8")
    if(Cor == "y"){
      # Correlation
      CorPath <- paste0(bg_folder0, "/Correlation/")
      dir.create(CorPath)
      corMethod <- COR_methods[rownames(COR_methods) == project2, colnames(COR_methods) == project1]
      
      if(!any(duplicated(data_tab1$Diff))){
        Otheromic <- data.frame(data_tab1[,2:ncol(data_tab1)], row.names = data_tab1$Diff, check.names = F) %>% t()
        Metabolites <- data.frame(data_tab2[,2:ncol(data_tab2)], row.names = data_tab2$Diff, check.names = F) %>% t()
        if(ncol(Otheromic) > 1 & ncol(Metabolites) > 1){
          if(abso == F) Metabolites <- log2(Metabolites+1)
          
          Cordata <- cbind(Otheromic, Metabolites)
          if(ncol(Cordata) > 2500) print("差异过多，相关性计算较慢，请稍等")
          CorTest1 <- corr.test(Cordata, method = corMethod, use = "pairwise.complete.obs", adjust = adjust, ci = FALSE)
          CorR1 <-CorTest1$r; CorP1<-CorTest1$p
    print("a")

          xlsCorR1 <- data.frame(ID=rownames(CorR1), CorR1, check.names=F)
          xlsCorP1 <- data.frame(ID=rownames(CorP1), CorP1, check.names=F)
          write.table(xlsCorR1, paste0(CorPath, "Corrplot_Coefficient.xls"), sep = "\t", quote = F, col.names = T, row.names = F)
          write.table(xlsCorP1, paste0(CorPath, "Corrplot_Pvalue.xls"), sep = "\t", quote = F, col.names = T, row.names = F)
          
          All_difnum <- ncol(CorR1)
          max_nchar <- max(max(nchar(colnames(CorR1))))
          if(All_difnum < 1001){
            width1 <- 30 + max_nchar * 0.4
            tlcex <- 1
            clcex <- 1.5
            if(All_difnum > 400){
              width1 <- 190
              tlcex <- width1/All_difnum * 1.5
              clcex <- 10
            }else if(All_difnum > 50){
              width1 <- width1 + (All_difnum-50)*0.4
              clcex <- All_difnum * 0.02
            }
                print("b")

            png(paste0(CorPath, "Corrplot.png"), width = width1, height = width1, units = "cm", res=300)
            CorPlot <- dev.cur()
            pdf(paste0(CorPath, "Corrplot.pdf"), width = width1/2.54, height = width1/2.54)
            dev.control("enable")
                   print("b-1")
         
            corrplot(CorR1, type="full", method="square", col = col(200), order="original", tl.cex=tlcex, tl.col="black", tl.pos="lt", cl.cex= clcex, mar=c(6,6,2,5))
            axis(side=2, at=length(Metabolites[1,])+0.5, labels="", col.axis="blue", las=2, pos=c(0,length(Metabolites[1,])+0.5), tck=-0.5, lwd=2, col="blue", lty=2)
            axis(side=3, at=length(Otheromic[1,])+0.5, labels="", col.axis="blue", las=2, pos=c(length(CorR1[1,])+0.5, length(Otheromic[1,])+0.5), tck=-0.5, lwd=2, col="blue", lty=2)
                   print("b-2")
            
            dev.copy(which = CorPlot)
                               print("b-a")

            dev.off()
                               print("b-b")

            dev.off()
                               print("b-c")

          }else if(All_difnum < 3000){
                                         print("b-d")

            cat("差异物总数过多（大于1000），Corrplot可视化效果不佳，只出具无差异物名称的缩略图，完整Corrplot建议取子集后再作图。\n",
                file = paste0(CorPath, "备注.txt"))
                   print("b-3")

            pdf(paste0(CorPath, "Corrplot-Thumb.pdf"), width = 50/2.54, height = 50/2.54)
            # CorPlot <- dev.cur()
            # dev.control("enable")
            # print("c")
            
            corrplot(CorR1,
                     type="full",
                     method="square",
                     col = col(200),
                     order="original",
                     tl.cex=1,
                     tl.col="black",
                     tl.pos="n",
                     cl.cex= 2,
                     mar=c(6,6,2,5))
            axis(side=2,
                 at=length(Metabolites[1,])+0.5,
                 labels="",
                 col.axis="blue", col="blue",
                 las=2,
                 pos=c(0,length(Metabolites[1,])+0.5),
                 tck=-0.5,
                 lwd=2, lty=2)
            axis(side=3,
                 at=length(Otheromic[1,])+0.5,
                 labels="",
                 col.axis="blue", col="blue",
                 las=2,
                 pos=c(length(CorR1[1,])+0.5, length(Otheromic[1,])+0.5),
                 tck=-0.5,
                 wd=2, lty=2)
         print("d")
  
            dev.off()

            png(paste0(CorPath, "Corrplot-Thumb.png"), width = 120, height = 120, units = "cm", res=100)
           #  CorPlot <- dev.cur()
           # dev.control("enable")
           #  print("c")
            
            corrplot(CorR1,
                     type="full",
                     method="square",
                     col = col(200),
                     order="original",
                     tl.cex=1,
                     tl.col="black",
                     tl.pos="n",
                     cl.cex= 2,
                     mar=c(6,6,2,5))
            axis(side=2,
                 at=length(Metabolites[1,])+0.5,
                 labels="",
                 col.axis="blue", col="blue",
                 las=2,
                 pos=c(0,length(Metabolites[1,])+0.5),
                 tck=-0.5,
                 lwd=2, lty=2)
            axis(side=3,
                 at=length(Otheromic[1,])+0.5,
                 labels="",
                 col.axis="blue", col="blue",
                 las=2,
                 pos=c(length(CorR1[1,])+0.5, length(Otheromic[1,])+0.5),
                 tck=-0.5,
                 wd=2, lty=2)
    print("d")

            dev.off()

          }else cat("差异物总数过多（大于5000），数据计算量太大，无法输出图片，建议取子集后再作图。\n",
                file = paste0(CorPath, "备注.txt"))
          print("b-d")
          # Heatmap
          if(project1 != "16s"){
          	CorTest2 <- corr.test(Otheromic, Metabolites, method = corMethod,use="pairwise.complete.obs", adjust=adjust, alpha=0.95, ci=FALSE)
          	}else CorTest2 <- corr.test(Metabolites, Otheromic, method = corMethod,use="pairwise.complete.obs", adjust=adjust, alpha=0.95, ci=FALSE)
          
          CorR2 <- CorTest2$r; CorP2<-CorTest2$p
                     print("b-e")

          xlsCorR2 <- data.frame(ID=rownames(CorR2), CorR2, check.names=F)
          xlsCorP2 <- data.frame(ID=rownames(CorP2), CorP2, check.names=F)
          write.table(xlsCorR2, paste0(CorPath, "Heatmap_Coefficient.xls"), sep = "\t", quote = F, col.names = T, row.names = F)
          write.table(xlsCorP2, paste0(CorPath, "Heatmap_Pvalue.xls"), sep = "\t", quote = F, col.names = T, row.names = F)
          Sign <- matrix(ifelse(t(CorP2)<0.001, "***", ifelse(t(CorP2)<0.05, "*", "")), nrow(t(CorP2)))
                     print("b-f")

          Other_difnum <- nrow(CorR2)
          Meta_difnum <- ncol(CorR2)
                       print("b-g")
        
          width2 <- 20 + max(nchar(colnames(CorR2)))*0.4
          height2 <- 20 + max(nchar(rownames(CorR2)))*0.4
          fontsize_Col <- 1
          fontsize_Row <- 1
                                 print("b-h")

          if(Other_difnum > 700){
            width2 <- 300
            fontsize_Row <- width2/Other_difnum * 1.3
          }else if(Other_difnum > 50) width2 <- width2 + (Other_difnum-50)*0.4
          if(Meta_difnum > 300){
            height2 <- 125
            fontsize_Row <- height2/Meta_difnum * 2
          }else if(Meta_difnum >50) height2 <- height2 + (Meta_difnum-50)*0.4
                        print("b-i")
         
          if(Other_difnum < 1500){
            if(Other_difnum > 1){
            png(paste0(CorPath, "Heatmap.png"),
                width = width2,
                height = height2,
                units ="cm",
                res=100)
                        print("b-j")
           
            pheatmap(t(CorR2),
                     col = colorRampPalette(c("#20B2AA", "white", "firebrick3"))(50),
                     display_numbers = Sign)
            dev.off()
            
            pdf(paste0(CorPath, "Heatmap.pdf"),
                width = width2/2.54,
                height = height2/2.54)
            pheatmap(t(CorR2),
                     col = colorRampPalette(c("#20B2AA", "white", "firebrick3"))(50),
                     display_numbers = Sign)
            dev.off()
                        print("b-k")
        
            while (!is.null(dev.list()))  dev.off() 
            }else cat("差异物过少，无heatmap结果。", file = paste0(CorPath, "备注.txt")) 
          }else{
            # 差异物过多，出无差异物名称的缩略图
            if(All_difnum < 1001) file.remove(paste0(CorPath, "备注.txt"))
            cat("差异物总数过多（大于1500），Heatmap可视化效果不佳，出具只有代谢组学差异物名称的缩略图，完整Heatmap建议取子集后再作图。", file = paste0(CorPath, "备注.txt"), append = T)
            png(paste0(CorPath, "Heatmap-Thumb.png"),
                width = 50,
                height = height2,
                units ="cm",
                res=300)
                        print("b-l")
            
            pheatmap(t(CorR2),
                     show_colnames = F,
                     col = colorRampPalette(c("#20B2AA", "white", "firebrick3"))(50),
                     display_numbers = Sign)
            dev.off()
                        print("b-m")
            
            pdf(paste0(CorPath, "Heatmap-Thumb.pdf"),
                width = 21,
                height = height2/2.54)
            pheatmap(t(CorR2),
                     show_colnames = F,
                     col = colorRampPalette(c("#20B2AA", "white", "firebrick3"))(50),
                     display_numbers = Sign)
            dev.off()
                         print("b-n")
           
            while (!is.null(dev.list()))  dev.off() 
          }
          
          # Network
          Network1 <- melt(CorR2,
                           id = c(colnames(CorR2), rownames(CorR2)),
                           variable.name = "group",
                           value.name = "r"
          )
          Network2 <- melt(CorP2,
                           id = c(colnames(CorP2), rownames(CorP2)),
                           variable.name = "group",
                           value.name = "P value"
          )
          Network <- merge(Network1,
                           Network2,
                           by = c("Var1","Var2")
          )
                         print("b-o")
         
          colnames(Network) <- c("Otheromics", "Metabolites", "Coefficient", "P value")
          if(project1 == "16s") colnames(Network)[1:2] <- c("Metabolites", "Otheromics")
          #新增两列用于CytoScape画边的颜色（LABEL）及粗细（ABS）
          Network$ABS <- abs(Network$Coefficient)
          myedge <- function(x){
            if (x>0) {
              return("pos")
            } else {
              return("neg")
            }
          }
                         print("b-p")
         
          Network$LABLE <- unlist(lapply(Network$Coefficient, myedge))
          Network <- unique(Network)
          NetworkPath <- paste0(bg_folder0, "/Network/")
          dir.create(NetworkPath)
          write.table(Network,
                      paste0(NetworkPath, "network.xls"),
                      sep = "\t",
                      quote = F,
                      row.names = F
          )
          netwData <- Network[Network$`P value` < 0.05 & Network$ABS > 0.5,]
                         print("b-q")
         
          remark <- "p<0.05&r>0.5"
          # if(project1 == "trans" | nrow(netwData) > 10000){
          if(project1 == "trans"){  
            netwData <- netwData[netwData$`P value` < 0.01,]
            remark <- "p<0.01&r>0.5"
            cat(remark, file = paste0(NetworkPath, "备注.txt"))
          }
                        print("b-r")

          if(nrow(netwData) != 0){
          	rownames(netwData) <- c(1:nrow(netwData))
            write.table(netwData, file = paste(NetworkPath, "network.txt",sep = ""),sep="\t",quote = FALSE,row.names = FALSE)
            Other <- unique(netwData$Otheromics)
            Meta <- unique(netwData$Metabolites)
            Meta_df <- data.frame(node=Meta, omics="Meta", numb=1)
            Trans_df <- data.frame(node=Other, omics="Other", numb=2)
            vertice_df <- rbind(Meta_df, Trans_df)
            # write.table(Trans,file=paste(NetworkPath,"Trans.txt",sep = ""),sep="\t",quote = FALSE,row.names = FALSE,col.names = FALSE)
            # write.table(Meta,file=paste(NetworkPath,"Meta.txt",sep = ""),sep="\t",quote = FALSE,row.names = FALSE,col.names = FALSE)
            netwData$numb <- ifelse(netwData$LABLE == "pos", 1, 2)
            graph <- graph_from_data_frame(netwData,
                                           directed = F,
                                           vertices = vertice_df)
            NetworkFun(path = NetworkPath, graph = graph,
                       nodesnum = nrow(netwData), nchar = max_nchar,
                       picname = "Network", Proj = project1)
                          print("b-s")
          
            if(length(igraph::degree(graph)) > 80 & project1 == "trans"){
              subNetworkPath <- paste0(NetworkPath, "/subNetwork/")
              dir.create(subNetworkPath)
              cfg <- cluster_fast_greedy(graph)
                           print("b-d")
           
              for(j in 1:max(cfg$membership)){
                nodes <- V(graph)[cfg$membership == j]
                graph_sub <- induced_subgraph(graph, nodes)
                picname_sub <- paste0("subNetwork_", j)
                NetworkFun(path = subNetworkPath, graph = graph_sub,
                           nodesnum = length(nodes), nchar = max(nchar(nodes)),
                           picname = picname_sub, Proj = project1)
                
                # 输出数据表
                g <- igraph.to.graphNEL(graph_sub)
                component <- connectedComp(g)[[1]]
                a <- match(component, netwData$Otheromics)
                b <- match(component, netwData$Metabolites)
                if(sum(!is.na(a)) > sum(!is.na(b))) index <- a else index <- b
                subnetwData <- netwData[index, -ncol(netwData)] %>% na.omit()
                write.table(subnetwData, paste0(subNetworkPath, "subNetwork_", j, ".xls"),
                            sep = "\t", quote = F, row.names = F)
              }
            }
          }else{
            remark <- paste0("不满足", remark)
            cat(remark, file = paste0(NetworkPath, "备注.txt"))
          }

       if(project1 == "16s"){
          write.table(data_tab1, paste0(bg_folder0, "/16s.txt"), sep = "\t", quote = F, row.names = F)
          write.table(data_tab2, paste0(bg_folder0, "/Metabolites.txt"), sep = "\t", quote = F, row.names = F)
          cor_p0.05 <- nrow(Network[Network$`P value`<0.05,])
          cor_p0.01 <- nrow(Network[Network$`P value`<0.01,])
          record <- c("差异菌属", nrow(data_tab1))
          record <- rbind(record, c("差异代谢物", nrow(data_tab2)))
          
          ScatterPath <- paste0(bg_folder0, "/ScatterPlot/")
          relation <- netwData[order(netwData$ABS, decreasing = T),]
          print(head(relation))
          write.csv(relation, file="relation111.csv",sep=",")
          dir.create(ScatterPath)
          if(exists("netwData")){
            # 散点图
            for(j in 1:nrow(relation)){
            #print("hello")
            #print(j)
            #print(relation$Otheromics[j])
            #print(data_tab1[relation$Otheromics[j],])
            #print(relation$Metabolites[j])
              Scatter <- rbind(data_tab1[relation$Otheromics[j],],
                               data_tab2[relation$Metabolites[j],])
                               
            #print("It's me~")
              Scatter <- data.frame(t(Scatter), gsub('-\\d+$',"", colnames(Scatter))) # data_tab1/data_tab2的colnames都被data_tab.Fun修改为tab-//d+$格式
              colnames(Scatter) <- c(Scatter[1, 1:2], "group")
              Scatter <- Scatter[-1,]
              Scatter[,1:2] <- as.data.frame(lapply(Scatter[,1:2], as.numeric))
              p <- ggplot(Scatter, aes(x=Scatter[,1], y= Scatter[,2])) +
                geom_smooth(method="lm", se=FALSE, color="grey", formula = y ~ x) +
                geom_point(aes(colour=group)) +
                annotate("text",
                         x=0.9*max(Scatter[,1], na.rm =T),
                         y=0.9*max(Scatter[,2], na.rm =T),
                         label=paste0("rho=", signif(relation$Coefficient[j],3)),
                         size=4) +
                annotate("text",
                         x=0.9*max(Scatter[,1], na.rm =T),
                         y=0.85*max(Scatter[,2], na.rm =T),
                         label=paste0("p=", signif(relation$`P value`[j],3)),
                         size=4) +
                xlab(colnames(Scatter)[1]) +
                ylab(colnames(Scatter)[2]) +
                theme(axis.title.x = element_text(size=10),
                      axis.title.y = element_text(size=10))
              p
              ggsave(filename = paste0(ScatterPath, "Scatterplot", j, ".png"),
                     plot = p, width = 6, height = 8)
            }
                          print("mmm")
          
            record <- rbind(record, c("p<0.05的关系对", cor_p0.05))
            record <- rbind(record, c("p<0.01的关系对", cor_p0.01))
            record <- rbind(record, c("差异关系对", nrow(netwData)))
            record <- rbind(record, c("正相关", nrow(netwData[netwData$LABLE == "pos", ])))
            record <- rbind(record, c("负相关", nrow(netwData[netwData$LABLE == "neg", ])))
            record <- rbind(record, c("散点图_代谢物", as.vector(relation$Metabolites[1])))
            record <- rbind(record, c("散点图_16s", as.vector(relation$Otheromics[1])))
            record <- rbind(record, c("散点图","需检查分布是否合理"))
          }else{
            cat(remark, file = paste0(ScatterPath, "备注.txt"))
            record <- rbind(record, c("不满足差异标准","NA"))
          }
          write.table(record, file = paste0(folder0, "/report_info.txt"), sep="\t", row.names = FALSE, col.names =FALSE, quote=FALSE)
          write.table(Network, file = paste0(folder0, "/relation.txt"), sep="\t", quote = FALSE, row.names = FALSE)
          write.table(Network, file = paste0(bg_folder0, "/relation.txt"), sep="\t", quote = FALSE, row.names = FALSE)
        }
        }else{
          cat("差异物过少或无差异物，无层次聚类热图。", file = paste0(CorPath, "备注.txt"))
          cat("差异物过少或无差异物，无网络图分析结果。", file = paste0(bg_folder0, "/备注.txt"))
          if(project1 == "16s") cat("\n差异物过少或无差异物，无散点图。", file = paste0(bg_folder0, "/备注.txt"), append = T)
          }
      }else cat("", file = paste0(folder0, "/", project1, "-", folder0, "有重复差异物.txt"))
    }
    print("9")
    if(Kegg == "y"){
    cpd <- File2[grep("query.cpd", File2)]
    map2query2 <- File2[grep(paste0("/",folder2, "/KEGG/map2query.txt"), File2)]
    print(map2query2)
    Enrich_file2 <- File2[grep(paste0("/",folder2, "/KEGG/Enrichment.txt"), File2)]
    
    file.append(paste0(folder0, "/all.ko"), cpd)  # 记得在后面KEGG时对all.ko去重，以及up.txt、down.txt
    file.copy(map2query2, paste0("/", folder0, "/map2query_M.txt"), overwrite = T)
    file.copy(Enrich_file2, paste0("/",folder0, "/Enrichment_M.txt"), overwrite = T)
                              print("mmm")

    if(length(tab) == 2){
      META_up <- File2[grep(paste0("/",folder2, "/KEGG/META_up.txt"), File2)]
      META_down <- File2[grep(paste0("/",folder2, "/KEGG/META_down.txt"), File2)]
      file.append(paste0(folder0, "/", "up_list.txt"), META_up)
      file.append(paste0(folder0, "/", "down_list.txt"), META_down)
      file.copy(META_up, paste0(folder0, "/", group2[i], "_meta_up.txt"))
      file.copy(META_down, paste0(folder0, "/", group2[i], "_meta_down.txt"))
    }
    print("10")
    # KEGG analysis
    allko <- read.table(paste0(folder0, "/all.ko"), sep = "\t", na.strings = "",
                        stringsAsFactors = F, quote = "", fill = T) %>% unique() %>% na.omit()
	print("c")
    colnames(allko) <- c("id", "keggid")    
    if(any(grepl('\\/', allko$keggid))){    
      recombiko <- allko[grepl('\\/', allko$keggid),]
      allko <- allko[!grepl('\\/', allko$keggid),]
      print("d")
      for(n in seq(nrow(recombiko))){
        kos <- unlist(strsplit(recombiko$keggid[n], '\\/'))
        kosdf <- data.frame(id = recombiko$id[n], keggid = kos)
        allko <- rbind(allko, kosdf)
        print("e")
      }
    }
                              print("mmm")

    print("a")
    if(length(map2query1) != 0){
	  M2Q_1 <- read.table(map2query1,
                      header = T, check.names = F, quote = "",
                      sep = "\t")
      if(project1 == "pro"){
        print("b")
        ko <- c()
        for(m in 1:nrow(M2Q_1)){
          vec <- str_split(M2Q_1$Seqs[m], "\\s")[[1]]
          ko <- c(ko, allko[match(vec, allko$id), 2] %>% paste(collapse = "|"))
          M2Q_1$Seqs[m] <- gsub("\\s", "\\|", M2Q_1$Seqs[m])
        }
        M2Q_1$KO_ID <- ko
        print("h")
        M2Q_1 <- M2Q_1 %>% select(Map_ID, Map_Name, Seqs, KO_ID, everything())
        Enrich1 <- Enrich1 <- read.table(Enrich_file1, header = T, sep = "\t", quote = "")
      }else if(project1 == "trans"){
        Enrich1 <- select(M2Q_1, Map_ID = ID,
                          Map_Name = Description,
                          p_value = ends_with("value"),
                          everything())
        M2Q_1 <- select(M2Q_1, Map_ID = ID,
                        Map_Name = Description,
                        Seqs = Gene_id,
                        Seqs_Num = Test,
                        KO_ID = KEGG_id,
                        everything())
      }
                                print("mmm")

      M2Q_2  <- read.table(map2query2,
                           header = T, check.names = F, quote = "",
                           sep = "\t")
      M2Q_1 <- arrange(M2Q_1, desc(Seqs_Num))
      M2Q_2 <- arrange(M2Q_2, desc(Num_cpd))
      spe_1 <- sub("([a-z]+)\\d+$", "\\1", M2Q_1$Map_ID[1])
      spe_2 <- sub("([a-z]+)\\d+$", "\\1", M2Q_2$Map_ID[1])
      M2Q_2$Map_ID <- sub(spe_2, spe_1, M2Q_2$Map_ID)
      print("11")
      M2Q <- inner_join(M2Q_1, M2Q_2, by = "Map_ID")
      if(nrow(M2Q) != 0){
        M2Q <- mutate(M2Q, Num = Seqs_Num + Num_cpd)
        M2Q$URL <- paste(paste0("https://www.kegg.jp/kegg-bin/show_pathway?", M2Q$Map_ID),
                         str_replace_all(M2Q$KO_ID, "\\|", "\\+"),
                         M2Q$cpd, sep = "+")
        if('cpd' %in% colnames(M2Q)){
          M2Q$cpd <- gsub("\\+", "\\|", M2Q$cpd)
          res <- M2Q %>% select(starts_with("Pathway_Hierarchy"),
                                Map_Name = Map_Name.x, Map_ID, Seqs,
                                KO_ID, cpdName, cpd, Num, URL) %>% arrange(desc(Num))
        }else if('cpdID' %in% colnames(M2Q)){
          M2Q$cpdID <- gsub("\\+", "\\|", M2Q$cpdID)
          res <- M2Q %>% select(starts_with("Pathway_Hierarchy"),
                                Map_Name = Map_Name.x, Map_ID, Seqs,
                                KO_ID, cpdName, cpdID, Num, URL) %>% arrange(desc(Num))
        }
        write.table(res, file = paste0(folder0, "/kegg.xls"), sep = "\t",
                    col.names = T, row.names = F, quote = F)
        write.table(res, file = paste0(KeggPath, "kegg.xls"), sep = "\t",
                    col.names = T, row.names = F, quote = F)
        # 共有通路展示图 TopMapStat_share.png
        intersected_pathway <- select(M2Q, Map_ID, 
                                      Map_Name = Map_Name.y,
                                      Others = Seqs_Num,
                                      Metabolites = Num_cpd,
                                      sum = Num)
        intersected_pathway <- arrange(intersected_pathway,
                                       desc(sum), desc(Others), desc(Metabolites))
        colnames(intersected_pathway)[colnames(intersected_pathway) == "Others"] <- omic1
        write.table(intersected_pathway, file = paste0(KeggPath, "TopMapStat_intersection.xls"),
                    sep = "\t", row.names = F, col.names = T, quote = F)
        TopMapStat <- melt(intersected_pathway[1:10, 2:4], id = c("Map_Name"),
                           variable.name = "group", value.name = "Number") %>% na.omit() %>% unique()
        maxrol <- nrow(TopMapStat)
        TopMapStat$Map_Name <- factor(TopMapStat$Map_Name,
                                      levels = unique(TopMapStat$Map_Name))
        print("12")
        if (maxrol >= 20) {
          p <- ggplot(data = TopMapStat, aes(x = Map_Name,y = Number,fill = group)) +
            geom_bar(stat = 'identity', width = 0.5, position=position_dodge(0.5), colour="black") +
            labs(x = "", y = paste0("Number of ", omic1, "/Metabolites"), title = "KEGG Pathways (10)") +
            ylim(0, max(TopMapStat$Number)*1.1) +
            theme_bw() +
            theme(
              panel.grid = element_blank(),
              panel.border = element_blank(),
              axis.line = element_line(size=0.6, colour="black"),
              axis.text.x = element_text(size = 9, face = "bold.italic",vjust = 1,hjust = 1,angle = 75),
              axis.title.y=element_text(size = 11, face = "bold",vjust = 1,hjust=0.5,margin = margin(c(30,25,0,0))),
              plot.title =element_text(size = -0.2*maxrol+14,face = "bold",hjust = 0.5),
              plot.margin = unit(c(2,3,2,2),"lines")
            ) +
            scale_fill_manual(values=c("lightblue","orange")) +
            guides(fill= guide_legend(title = NULL)) +
            geom_text(aes(label = TopMapStat$Number), position = position_dodge(0.5),vjust = -0.5, hjust = 0.5)
          
        }else{
          p <- ggplot(data = TopMapStat, aes(x = Map_Name, y = Number, fill = group)) +
            geom_bar(stat = 'identity', width = 0.5, position=position_dodge(0.5), colour="black") +
            labs(x = "", y = paste0("Number of ", omic1, "/Metabolites"), title = "KEGG Pathways") +
            ylim(0, max(TopMapStat$Number)*1.1) +
            theme_bw() +
            theme(
              panel.grid = element_blank(),
              panel.border = element_blank(),
              axis.line = element_line(size=0.6, colour="black"),
              axis.text.x = element_text(size = -0.2*maxrol+12, face = "bold.italic",vjust = 1,hjust = 1,angle = 75),
              axis.title.y=element_text(size = -0.2*maxrol+13, face = "bold",margin = margin(c(0,25,0,0))),
              plot.title =element_text(size = -0.2*maxrol+14,face = "bold",hjust = 0.5),
              plot.margin = unit(c(2,3.5,1,2.5),"lines")
            ) +
            scale_fill_manual(values=c("lightblue","orange")) +
            guides(fill= guide_legend(title = NULL)) +
            geom_text(aes(label = TopMapStat$Number), position = position_dodge(0.5),vjust = -0.5, hjust = 0.6)
        }
        
        ggsave(paste0(KeggPath, "TopMapStat_share.png"), plot = p,
               device = "png", width = 26, height = 22, units = "cm", dpi=300)
        ggsave(paste0(KeggPath, "TopMapStat_share.pdf"), plot = p,
               device = "pdf", width = 26/2.54, height = 22/2.54)
        # KEGG map
        map2query <- res[, 3:ncol(res)]
        KeggMapPath <- paste0(KeggPath, "map/")
        dir.create(KeggMapPath)
        if(length(tab) > 2){
          remarks <- c()

          for(m in 1:nrow(map2query)){
            if (paste0(map2query$Map_ID[m], ".png") %in% list.files(path = KeggMapPath, pattern = ".png")){
              next
            }
            url <- map2query$URL[m]
            url1 <- unlist(strsplit(url,"\\?"))
            # url1 <- levels(as.factor(url1))
            res_url <- paste0("https://www.kegg.jp/kegg-bin/show_pathway?", url1[2])
            
            if(nchar(res_url) > 2020){
              res_url <- map2query$URL[m]
              if(nchar(res_url) > 2020){
                res_url <- sub("\\+.*$", "", res_url)
                remark <- paste0(map2query$Map_ID[m], "差异物过多，无法在map上标色，仅出具未标色map图。\n")
              }
              remarks <- c(remarks, remark)
            }
            #get_pic(url = res_url, pathway_id = map2query$Map_ID[m])
            
          }
        }else if(length(tab) == 2){
print("uplist")
          uplist <- read.table(paste0(folder0, "/up_list.txt"), sep = "\t",
                               stringsAsFactors = F, quote = "\"",fill=T) %>% unique()
print("downlist")
          downlist <- read.table(paste0(folder0, "/down_list.txt"), sep = "\t",
                                 stringsAsFactors = F, quote = "\"",fill=T) %>% unique()
print("noup&downlist")
          upko <- filter(allko, id %in% uplist$V1)
          downko <- filter(allko, id %in% downlist$V1)
         print("13") 
          ## pathway map ##
          remarks <- c()
         # for(m in 1:nrow(map2query)){
         #   if (paste0(map2query$Map_ID[m], ".png") %in% list.files(path = KeggMapPath, pattern = ".png")){
         #     next
         #   }
         #   url <- paste0("https://www.genome.jp/kegg-bin/show_pathway?", map2query$Map_ID[m])
         #   res_list <- read_html(url) %>% html_nodes("area")
         #   res <- plyr::llply(res_list, function(x){
         #     shape <- html_attr(x, "shape")
         #     coords <- html_attr(x, "coords")
         #     title <- html_attr(x, "title")
         #     href <- paste0("http://www.kegg.jp", html_attr(x, "href"))
         #     keggid <- strsplit(strsplit(href, "\\?")[[1]][2], "\\+")[[1]]
         #     keggid <- strsplit(strsplit(href, "entry\\/")[[1]][2], "\\+")[[1]]
         #     
         #     info <- list()
         #     if (any(upko$keggid %in% keggid)){
         #       pro_up_ids <- upko$id[upko$keggid %in% keggid]
         #       for(j in 1:length(pro_up_ids)){
         #         proid2keggid <- upko$keggid[pro_up_ids[j] == upko$id]
         #         # proid2information <- DEP_file$information[pro_up_ids[j] == DEP_file$proid]
         #         info <- dplyr::combine(info, list(c(list(title = proid2keggid), list(subTitle = "Up"))))
         #       }
         #     }
         #     if (any(downko$keggid %in% keggid)){
         #       pro_down_ids <- downko$id[downko$keggid %in% keggid]
         #       for(j in 1:length(pro_down_ids)){
         #         proid2keggid <- downko$keggid[pro_down_ids[j] == downko$id]
         #         # proid2information <- DEP_file$information[pro_down_ids[j] == DEP_file$proid]
         #         info <- dplyr::combine(info, list(c(list(title = proid2keggid), list(subTitle = "Down"))))
         #       }
         #     }
         #     
         #     if (length(info) == 0){
         #       list(shape = shape, coords = coords, href = href, title = title)
         #     }else{
         #       list(shape = shape, coords = coords, href = href, title = title, info = info)
         #     }
         #   })
         #   
         #   col_url <- lapply(res, function(x){
         #     
         #     if (!is.null(x$info)){
         #       subtitle <- unlist(lapply(x$info, function(x)x["subTitle"]))
         #       
         #       if (any(grepl("up", subtitle, ignore.case = T)) & any(grepl("down", subtitle, ignore.case = T))){
         #         col <- paste0(unlist(lapply(x$info, function(x){x["title"]})), "%09", "yellow")
         #       }else{
         #         col <- ifelse(grepl("up", subtitle, ignore.case = T),
         #                       paste0(unlist(lapply(x$info, function(x){x["title"]})), "%09", "red"),
         #                       paste0(unlist(lapply(x$info, function(x){x["title"]})), "%09", "green"))
         #       }
         #     }
         #   })
         #   col_url <- unique(na.omit(unlist(col_url)))
         #   res_url <- paste0("https://www.kegg.jp/kegg-bin/show_pathway?",
         #                     map2query$Map_ID[m], "/", paste(col_url, collapse = "/"))

         #   if(nchar(res_url) > 2020){
         #     res_url <- map2query$URL[m]
         #     if(!grepl("https", res_url)){
         #       res_url <- sub("http", "https", res_url)
         #       remark <- paste0(map2query$Map_ID[m], "差异物过多，仅在map图上标注差异，不区分上下调。\n")
         #     }
         #     if(nchar(res_url) > 2020){
         #       res_url <- sub("\\+.*$", "", res_url)
         #       remark <- paste0(map2query$Map_ID[m], "差异物过多，无法在map上标色，仅出具未标色map图。\n")
         #     }
         #     remarks <- c(remarks, remark)
         #   }
         #   #get_pic(url = res_url, pathway_id = map2query$Map_ID[m])
         # }
         
      }else cat("无共有通路，故无KEGG注释结果。", file = paste0(KeggPath, "备注.txt"))
      
      keggcheck <- rbind(keggcheck,
                             c(group0[i],
                               nrow(map2query),
                               length(list.files(path = KeggMapPath, pattern = "png"))))

      # Venn
      print("14")
      VennPath <- paste0(bg_folder0, "/Venn/")
      dir.create(VennPath)
      vennlist <- list("Other" = M2Q_1$Map_ID, "Metabolite" = M2Q_2$Map_ID)
      names(vennlist)[1] <- ifelse(project1 == "pro", "Protein", omic1)
      venn <- venn.diagram(vennlist, filename = NULL, fill = c("#1E90FF","#FFEC8B"), scaled = F,
                           cat.fontface = "bold", cat.col = c("black","black"), cat.pos = c(-5, 5),
                           lwd = 1, lty = 1, cex=1,cat.cex=0.8, col = c("black","black"), 
                           alpha = 0.5, reverse=TRUE, cat.fontfamily = "sans")
      overlap_state <- calculate.overlap(vennlist)
      overlap <- overlap_state$a3
      uniq1 <- overlap_state$a1[!overlap_state$a1 %in% overlap_state$a3]
      uniq2 <- overlap_state$a2[!overlap_state$a2 %in% overlap_state$a3]
      len <- max(length(vennlist[[1]]), length(vennlist[[2]]))
      res_venn <- data.frame(matrix(NA, nrow = len, ncol = 3))
      
      if(length(overlap) != 0){
        res_venn[1:length(overlap),1] <- overlap
      }else res_venn[1:length(overlap),1] <- NA
      res_venn[1:length(uniq1),2] <- uniq1
      res_venn[1:length(uniq2),3] <- uniq2
      colnames(res_venn) <- c(paste0(omic1, "_Metabolites_overlap"),
                              paste0(omic1, "_uniq"),
                              "Metabolites_uniq")
      write.table(res_venn, file = paste0(VennPath, "venn.xls"), sep = "\t",
                  col.names = T, row.names = F, quote = F, na = "")
      png(filename = paste0(VennPath, "venn.png"), width = 12,
          height = 12, units ="cm", bg="white",res=300)
      grid.draw(venn)
      dev.off()
      
      pdf(paste0(VennPath, "venn.pdf"), width = 12/2.54, height = 12/2.54)
      grid.draw(venn)
      dev.off()
      
      file.remove(list.files(pattern = "VennDiagram*"))
      
      # KEGG注释
      write.table(M2Q_1, file = paste0(KeggPath, omic1, "(TopMapStat).xls"),
                  sep = "\t", col.names = T, row.names = F, quote = F)
      write.table(M2Q_2, file = paste0(KeggPath, "Metabo(TopMapStat).xls"),
                  sep = "\t", col.names = T, row.names = F, quote = F)
      
      # Top10展示:TopMapStat_combine.png
      all_map <- full_join(M2Q_1, M2Q_2, by = "Map_ID")
      all_map$Map_Name <- ifelse(!is.na(all_map$Map_Name.x),
                                 all_map$Map_Name.x, all_map$Map_Name.y)
      comb <- select(all_map, Map_ID, Map_Name, Others = Seqs_Num, Metabolites = Num_cpd)
      Top1 <- arrange(comb, desc(Others))[(1:10),]
      Top2 <- arrange(comb, desc(Metabolites))[(1:10),]
      Top <- rbind(Top1, Top2) %>% unique()
      Top[is.na(Top)] <- 0
      Top <- arrange(Top, desc(Others), desc(Metabolites))
      colnames(Top)[colnames(Top) == "Others"] <- omic1
      write.table(Top, file = paste0(KeggPath, "TopMapStat_Top10.xls"),
                  sep = "\t", row.names = F, col.names = T, quote = F)
      
      Topcombine <- melt(Top[,2:4], id = c("Map_Name"),
                         variable.name = "group",
                         value.name = "Number")
      Topcombine$Map_Name <- factor(Topcombine$Map_Name,
                                    levels = unique(Topcombine$Map_Name))
      maxtop <- nrow(Topcombine)
      
      if (maxtop >= 20) {
        width <- 35; height <- 22
        p <- ggplot(data = Topcombine,mapping = aes(x = Map_Name,y = Number,fill = group)) +
          geom_bar(stat = 'identity', width = 0.5, position=position_dodge(0.5), colour="black") +
          labs(x = "", y = paste0("Number of ", omic1, "/Metabolites"), title = "KEGG Pathways (Top 10)") +
          ylim(0, max(Topcombine$Number)*1.1) +
          theme_bw() +
          theme(
            panel.grid = element_blank(), 
            panel.border = element_blank(), 
            axis.line = element_line(size=0.6,colour="black"),
            axis.text.x = element_text(size = 9, face = "bold.italic", vjust = 1, hjust = 1, angle = 75),
            plot.title =element_text(size = 14,face = "bold",hjust = 0.5),
            plot.margin = unit(c(2,3,2,2),"lines")
          ) +
          scale_fill_manual(values=c("lightblue","orange")) +
          guides(fill= guide_legend(title = NULL)) +
          geom_text(aes(label = Number), position = position_dodge(0.5), vjust = -0.5, hjust = 0.5)
        
      }else{
        width <- 28; height <- 20
        p <- ggplot(data = Topcombine, aes(x = Map_Name,y = Number, fill = group)) +
          geom_bar(stat = 'identity', width = 0.5, position = position_dodge(0.5), colour="black") +
          labs(x = "", y = paste0("Number of ", omic1, "/Metabolites"), title = "KEGG Pathways") +
          ylim(0, max(Topcombine$Number)*1.1) +
          theme_bw() +
          theme(
            panel.grid = element_blank(),
            panel.border = element_blank(),
            axis.line = element_line(size = 0.6, colour = "black"),
            axis.text.x = element_text(size = -0.2*maxtop+12, face = "bold.italic",vjust = 1,hjust = 1,angle = 45),
            axis.title.y=element_text(size = -0.2*maxtop+13, face = "bold",margin = margin(c(0,25,0,0))),
            plot.title =element_text(size = -0.2*maxtop+14,face = "bold",hjust = 0.5),
            plot.margin = unit(c(2,3.5,1,2.5),"lines")
          ) +
          scale_fill_manual(values=c("lightblue","orange")) +
          guides(fill= guide_legend(title = NULL)) +
          geom_text(aes(label = Number), position = position_dodge(0.5), vjust = -0.5, hjust = 0.5)
      }
      ggsave(paste0(KeggPath, "TopMapStat_combine.png"), plot = p,
             device = "png", width = width, height = height, units = "cm", dpi=300)
      ggsave(paste0(KeggPath, "TopMapStat_combine.pdf"), plot = p,
             device = "pdf", width = width/2.54, height = height/2.54)

      }else cat("无共有通路，故无KEGG注释结果。", file = paste0(KeggPath, "备注.txt"))
      print("15")
      # Enrichment
      if(length(Enrich_file1) != 0){
        # Enrich1 <- read.table(paste0(folder0, "/Enrichment_P.txt"), header = T, sep = "\t", quote = "")
        # Enrich1 <- read.table(Enrich_file1, header = T, sep = "\t", quote = "")
        colnames(Enrich1) <- tolower(colnames(Enrich1))
        colnames(Enrich1) <- gsub("\\.", "_", colnames(Enrich1))
        Enrich1 <- Enrich1 %>% select(Map_ID = "map_id", Map_Name = "map_name",
                                      Test_1 = test, Pvalue_1 = "p_value",
                                      FDR_1 = fdr)
        Enrich1 <- arrange(Enrich1, Pvalue_1)
        # Enrich2 <- read.table(paste0(folder0, "/Enrichment_M.txt"), header = T, sep = "\t", quote = "")
        Enrich2 <- read.table(Enrich_file2, header = T, sep = "\t", quote = "")
        Enrich2 <- Enrich2 %>% select(Map_ID, 
                                      Test_M = Test,
                                      Pvalue_M = "p.value",
                                      FDR_M = FDR)
        Enrich2 <- arrange(Enrich2, Pvalue_M)
        Enrich2$Map_ID <- sub(spe_2, spe_1, Enrich2$Map_ID)
        
        Enrich <- inner_join(Enrich1, Enrich2, by = "Map_ID")
        both_significance <- filter(Enrich, Pvalue_1 < 0.05 & Pvalue_M < 0.05)
        
        KeggEnrichPath <- paste0(bg_folder0, "/PathwayEnrichment/")
        dir.create(KeggEnrichPath)
        
        if(nrow(Enrich) != 0){
          if(nrow(both_significance) != 0){
            tmp <- data.frame(Map_Name = both_significance$Map_Name, 
                              Others = both_significance$Pvalue_1, 
                              Metabolites =both_significance$Pvalue_M)
            colnames(tmp)[colnames(tmp) == "Others"] <- omic1
            Enrichdat <- melt(head(tmp, 20),id = c("Map_Name"), variable.name = "group", value.name = "Pvalue")
            Enrichdat$Map_Name <- factor(Enrichdat$Map_Name, levels = unique(Enrichdat$Map_Name))
            
            p <- ggplot(Enrichdat, aes(x = Map_Name, y = -log10(Pvalue), fill = group)) +
              geom_bar(stat = 'identity', width = 0.5, position = position_dodge(0.5)) +
              labs(y = "-log10(Pvalue)", x = "KEGG Pathways") +
              ylim(0, max(-log10(Enrichdat$Pvalue))*1.1) +
              coord_flip() +
              theme_bw() +
              theme(
                panel.grid = element_blank(),
                panel.border = element_blank(),
                axis.line = element_line(size = 0.8,colour = "black"),
                axis.text.x = element_text(size = 12, face = "bold",colour="black"),
                axis.text.y = element_text(size = 13,colour="black"),
                axis.title.x = element_text(margin = margin(20,0,0,0),size = 13),
                axis.title.y = element_text(margin = margin(0,30,0,20),size = 16),
                plot.margin = unit(c(2,3,2,2),"lines")
              ) +
              scale_fill_manual(values=c("blue", "darkorange")) +
              guides(fill= guide_legend(title = NULL)) +
              geom_hline(yintercept = (-log10(0.05)),linetype = "dashed")
            
            height <- 8
            if(nrow(tmp) > 5) height <- height + (nrow(tmp) - 5) * 0.4
            ggsave(paste0(KeggEnrichPath, "KEGGcombine_Enrichment.png"), plot = p,
                   device = "png", width = 25, height = height, units = "cm", dpi=300)
            ggsave(paste0(KeggEnrichPath, "KEGGcombine_Enrichment.pdf"), plot = p,
                   device = "pdf", width = 25/2.54, height = height/2.54)
            
            colnames(both_significance) <- sub("1", str_sub(omic1, end = 1), colnames(both_significance))
            write.table(both_significance, paste0(KeggEnrichPath, "Pathway_both_Enrichment.xls"),
                        sep = "\t", col.names = T, row.names = F, quote = F)
          }else cat("无共有通路在两组学中都具有显著性，故没有KEGG富集柱状图结果。",
                    file = paste0(KeggEnrichPath, "备注.txt"))
          
          colnames(Enrich) <- sub("1", str_sub(omic1, end = 1), colnames(Enrich))
          write.table(Enrich, paste0(KeggEnrichPath, "PathwayEnrichment.xls"), 
                      sep = "\t", col.names = T, row.names = F, quote = F)
        }else cat("无共有通路，故没有KEGG富集柱状图结果。",
                  file = paste0(KeggEnrichPath, "备注.txt"))
      }
    }else cat("无KEGG结果。", file = paste0(KeggPath, "备注.txt"))
  }
    
    if(O2PLS == "y"){
      O2_Path <- paste0(folder0, "/O2PLS/")
      dir.create(O2_Path)
      if(project1 == "pro"){
        PRO_File <- File1[grep(paste0("/", folder1, "/CLUSTER/1.txt"), File1)]
        if(!length(PRO_File)){
          DiffFile <- File1[grep("差异分析列表.xlsx", File1)][1]
          sheetnames <- getSheetNames(DiffFile)
          if(length(tab) == 2){
            targetsheet <- paste0(folder1, "显著性差异分析")
          }else targetsheet <- gsub("\\|", "_", group1[i])
          diffdata1 <- read.xlsx(DiffFile, sheet = targetsheet)
          Difflist1 <- read.table(File1[grep(paste0("/", folder1, "/CLUSTER/cluster_list.txt"), File1, ignore.case = T)], header = T, quote = "", sep = "\t")
          PRO <- diffdata1[match(Difflist1[,1], diffdata1[,1]),]
          
          sample_tab <- data.frame(sample = 1, group = 1)
          for(j in 1:length(tab)){
            sample_tab <- rbind(sample_tab, filter(inputname1, group == tab[j]))
          }
          uniq_sample <- unique(sample_tab[-1,1])
          
          for(m in 1:length(uniq_sample)){
            x <- grep(paste0(uniq_sample[m], "\\W"), paste0(colnames(PRO) ,"/REF")) # paste0(colnames(PRO) ,"/REF")方便抓到
            if(length(x) == 1){
              colnames(PRO)[x] <- uniq_sample[m]
            }else print("check regex to match sample id!")
          }
        }else PRO <- read.table(PRO_File, header = T, sep = "\t", quote = "", check.names = FALSE)
        tmp_pro <- data_tab.fun(Data = PRO, Tab = tab, Sample = inputname1)
        data_tab1_o2 <- tmp_pro[[1]]# ; repeated1_o2 <- tmp_pro[[2]]
      }else if(project1 == "trans"){
        if(any(grepl("gene_fpkm.xls", File1))){
          TRANS_File <- File1[grep("gene_fpkm.xls", File1)][1]
          TRANS <- read.table(TRANS_File, header = T, sep = "\t", quote = "", check.names = F)
          Difgene <- data_tab1$Diff
          TRANS <- TRANS[match(Difgene, TRANS[,1]),]
          tmp_trans <- data_tab.fun(Data = TRANS, Tab = tab, Sample = inputname1)
          data_tab1_o2 <- tmp_trans[[1]]# ; repeated1_o2 <- tmp_trans[[2]]
        }else print("No gene_fpkm file")
      }
      if(exists("data_tab1_o2")){
        Line1 <- c("group", rep(tab, repeated2))
        o2pls <- rbind(Line1, data_tab2, data_tab1_o2)
        o2pls[o2pls == 0] <- NA
        write.xlsx(o2pls, paste0(O2_Path, "O2PLS.xlsx"))
      }else cat("", file = paste0(O2_Path, "检查蛋白或转录数据是否完整.txt"))
    }
}




print("16")
if(PCA == "y"){
  dir.create("PCA")

  if(project1 == "pro"){
    pcaFile1 <- File1[grep("附件1_.*鉴定列表.xlsx", File1)][1]
    print("k1")
    if(!is.na(pcaFile1)){
      pcaData1 <- read.xlsx(pcaFile1)
      print(colnames(pcaData1))
      #if(any(grepl("^QC\\W", colnames(pcaData1)))){
      #pcaData1 <-pcaData1[,-grep("QC",colnames(pcaData1))]
      #}#2
      uniq_inputname1 <- inputname1$sample
      print(uniq_inputname1)
      print(colnames(pcaData1))
      if(any(grepl("\\.Count$", colnames(pcaData1)))){
      print(grepl("\\.Count$", colnames(pcaData1)))
      print(colnames(pcaData1))
        pcaData1 <- pcaData1[,-c(grep("\\.Count$", colnames(pcaData1)),
                                 grep("\\.Variability", colnames(pcaData1)))]
      }
#print(colnames(pcaData1))
      print("k2")
      print(colnames(pcaData1))
      #print(uniq_inputname1)
      tmp_pca1 <- pcaData1[,1]
      for(m in 1:length(uniq_inputname1)){
       if ("LFQ.intensity" %in% colnames(pcaData1)){
         x <- grep(paste0("LFQ.intensity.",uniq_inputname1[m]), paste0(colnames(pcaData1)))
       }else if("REF" %in% unlist(strsplit(colnames(pcaData1),"/"))){
         x <- grep(paste0("^",uniq_inputname1[m]), paste0(colnames(pcaData1)))
       }else if("Intensity"%in% unlist(strsplit(colnames(pcaData1),"\\."))){
       x <- grep(paste0("Intensity.",uniq_inputname1[m]), paste0(colnames(pcaData1)))
       }else{
         x <- grep(paste0(uniq_inputname1[m],"$"), paste0(colnames(pcaData1))) }
        #print(paste0(uniq_inputname1[m]),"$") 
        if (length(x)>1){print (x)}
        print(x)
        if(length(x) == 1){
          colnames(pcaData1)[x] <- uniq_inputname1[m]
          
          print("k4")
          tmp_pca1 <- data.frame(tmp_pca1, pcaData1[,x])
        }else print("check regex to match sample id!")
      }
       #print(colnames(tmp_pca1))
     if((length(colnames(tmp_pca1))-1)==length(uniq_inputname1)){print("抓取数据正确")}else{print("抓取数据缺列")}
      print("k3")
      print(colnames(tmp_pca1))
      colnames(tmp_pca1) <- c("Protein", uniq_inputname1)
      if(pcaLog2 == "y") tmp_pca1[,2:ncol(tmp_pca1)] <- log2(tmp_pca1[,2:ncol(tmp_pca1)]+1)
      print("k5")
      pca1 <- channelFilter(Data = tmp_pca1, Sample = pca_sample1)
      if("Sequence.window" %in% colnames(pcaData1)) pca1$ID <- paste0(rownames(pca1), '.', pca1$ID)
    }else print("没有附件1鉴定列表，无法提取PCA数据")
  }else if(project1 == "trans"){
    TRANS_File <- File1[grep("gene_fpkm.xls", File1)][1]
    if(!is.na(TRANS_File)){
      tmp_pca1 <- read.table(TRANS_File, header = T, sep = "\t", quote = "", check.names = F)
      if(nrow(tmp_pca1) > 10000) print("基因过多，PCA数据提取较慢，请稍等")
      print("k7")
      pca1 <- channelFilter(Data = tmp_pca1, Sample = pca_sample1)
      print("k6")
    }else print("没有gene_fpkm.xls，无法提取PCA数据")
  }
  print("a")
  if(project2 == "nt"){
    Mpos_file <- File2[grep("pos-dele-iso.csv", File2)][1]
    Mneg_file <- File2[grep("neg-dele-iso.csv", File2)][1]
    print("b")
    if(all(!is.na(Mpos_file), !is.na(Mneg_file))){
      posNor <- M.ExtractNor(FilePath = Mpos_file, Sample = pca_sample2)[[1]]
      negNor <- M.ExtractNor(FilePath = Mneg_file, Sample = pca_sample2)[[1]]
      Line1 <- M.ExtractNor(FilePath = Mneg_file, Sample = pca_sample2)[[2]]
      pca2 <- rbind(Line1, posNor, negNor)
    }else print("没有dele-iso文件，无法提取PCA数据")
  }else if(project2 == "t"){
    if(grepl("脂肪酸", CorFile2)){
      tmp_pca2 <- read.xlsx(CorFile2, sheet = "含量整合")
    }else tmp_pca2 <- read.xlsx(CorFile2, sheet = 1)
    pca2 <- channelFilter(Data = tmp_pca2, Sample = pca_sample2)
  }else if(project2 == "l"){
    lipid_file <- File2[grep("normeddata_for_simca.xlsx", File2)][1]
    if(!is.na(lipid_file)){
      tmp_pca2 <- read.xlsx(lipid_file, check.names = F)
      # tmp_pca2$LipidIon <- paste0(rownames(tmp_pca2), "_", tmp_pca2$LipidIon)
      pca2 <- channelFilter(Data = tmp_pca2, Sample = pca_sample2)
    }else print("没有data.txt，无法提取PCA数据")
  }
  write.xlsx(pca1, "PCA/PCA-Other.xlsx")
  write.xlsx(pca2, "PCA/PCA-Meta.xlsx")
  print("c")
}

if(WGCNA == "y"){
  if(project2 == "l"){
    dir.create("WGCNA")
    alldataFile <- File2[grep("附件1.Lipidomics表.xlsx$", File2)]
    alldata <- read.xlsx(alldataFile, check.names = F)
    WGCNAdata <- channelFilter(Data = alldata, Sample = pca_sample2)
    WGCNAdata <- WGCNAdata[-1,]
    WGCNAdata1 <- data.frame(alldata[,3:4], WGCNAdata, check.names = F)
    write.table(WGCNAdata1, 'WGCNA/data.txt', sep = '\t', quote = F, row.names = F)
  }
}
print("17")
# check files #
#if(Kegg == "y"){
#  keggcheck <- keggcheck[-1,]
#  write.table(keggcheck, "check_kegg_map.txt", row.names = F, sep = "\t", quote = F)
#  if(length(remarks)) cat(remarks, file = paste0(KeggMapPath, "map标色备注.txt"))
#}
print("18")
#logtxt <- data.frame(parameters = 1, details = 1)
#logtxt <- rbind(logtxt,
#               c("其他组学类型", omic1),
#                c("代谢组学类型", project2),
#                c("16s差异筛选方法", ifelse(project1 == "16s", rDNA_method, "非16s联合")),
#                c("是否做相关性分析", Cor),
#                c("相关系数计算方法", ifelse(Cor == "y", corMethod, "不进行相关性分析")),
#                c("相关性p值校正方法", ifelse(Cor == "y", adjust, "不进行相关性分")),
#                c("是否做KEGG", Kegg),
#                # c("KEGG是否分上下调", ifelse(Kegg == "y", KeggUD, "不进行KEGG分析")),
#                c("KEGG物种", ifelse(Kegg == "y", spe_1, "不进行KEGG分析")),
#                c("是否做O2PLS", O2PLS),
#                c("是否做WGCNA", WGCNA),
#                c("是否做PCA", PCA),
#                c("PCA蛋白是否取log2", ifelse(PCA == "y", pcaLog2, "不进行PCA分析")),
#                c('代谢组相关性计算是否取log2', ifelse(abso == FALSE, '取了log2', '没取log2')))
#logtxt <- logtxt[-1,]
#write.table(logtxt, "log.txt", row.names = F, sep = "\t", quote = F)
