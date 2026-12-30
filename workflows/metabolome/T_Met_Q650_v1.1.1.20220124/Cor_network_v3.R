arg <- commandArgs(T) #
path <- arg[1]
# path<- ("E:\\优化\\非靶\\") #
setwd(path)  #当前文件夹路径
print("/database/metabolome/code_Version2/Correlation/Cor_network_v2.R")
suppressMessages(library(RColorBrewer))
suppressMessages(library(corrplot))
suppressMessages(library(psych))
suppressMessages(library(dplyr))

suppressMessages(library(reshape2))
suppressMessages(library(igraph))
suppressMessages(library(Rgraphviz))
suppressMessages(library(RBGL))
suppressMessages(library(circlize))
suppressMessages(library(ComplexHeatmap))
suppressMessages(library(stringr))
library(gridBase)
library(openxlsx)
options(warn = -1)
#col1 <- colorRampPalette(c("#7F0000","red","#FF7F00","yellow","white","cyan", "#007FFF", "blue","#00007F"))   # 9色调色板
col1 <- colorRampPalette(c("#00007F","blue","#007FFF","cyan","white","yellow","#FF7F00","red","#7F0000"))
col2 <- colorRampPalette(c("#053061", "#2166AC","#4393C3", "#92C5DE", "#D1E5F0", "#FFFFFF", "#FDDBC7","#F4A582", "#D6604D", "#B2182B","#67001F"))
resultdir <- list.dirs(getwd(),full.names = TRUE,recursive = FALSE) 
resultdir <- resultdir[grepl("_vs_|_",resultdir)]
print("xxxxxxxxxxxxxx1111111111")
database0 = paste0(path,"/file11.xls")
#database0 <- read.xlsx(xlsxFile = database0, sheet = 1, colNames = T,check.names = F)
#file <- "file11.xls"
#class
database0 <- read.csv(database0,header=T,sep="\t",check.names=FALSE)
database0$Name <- tolower(database0$Name)
colnames(database0)[1] <- "lowername"


for (difdir in resultdir) {
  print(difdir)
  #ionlist <- c("neg","pos")
  #for(i in 1:length(ionlist)) {
  #  ion <- ionlist[i]
  #  if(ion == "pos"){
  #    dataPath <- paste0(difdir,"/Cluster-pos/")
  #  }else if(ion == "neg"){
  #    dataPath <- paste0(difdir,"/Cluster-neg/")
  #  }else {
  #    ion <- ""
  #    dataPath <- paste0(difdir,"/Cluster/")
  #  }
    dataPath <- paste0(difdir,"/Cluster-Q350/")
    print(dataPath)
    Data <- read.table(paste0(dataPath,"1.txt"),sep="\t",header=T,check.names=F,row.names = 1,quote ="")
    path_pack <- strsplit(difdir,"/")
    folder <- path_pack[[1]][length(path_pack[[1]])]
    NetworkPath <- paste0(path,"/报告及附件/附件2 Result/05. Bioinformatics Analysis/Correlation Analysis/",folder,"/")
    #print(NetworkPath)
    dir.create(NetworkPath, recursive = T,showWarnings = F)
    if (nrow(Data) > 4){
    #Data <- Data[order(nchar(rownames(Data))),]
    #NetworkPath <- paste0("..","/Network", ion, "/",sep="")
    
    LogData <- log2(Data+1)
    #Cor <-cor(t(LogData), use ="na.or.complete",method="pearson")
    # tryCatch({
    #     Cor <-cor(t(LogData), use ="pairwise.complete.obs",method="pearson")
    #     CorData <- cbind(colnames(Cor),Cor)
    #     write.table(CorData,file=paste(NetworkPath,"Correlation.csv",sep=""),sep=",",na=" ",row.names=FALSE, col.names = TRUE)     # 输出指定到文件夹
    #     res1 <- cor.mtest(t(LogData), conf.level = 0.95)  #可设置置信区间 下文p.mat = res1$p #19.07.11更新
    # },error=function(e){
    #   print("error road")
    #   td = t(LogData)
    #   library(impute)
    #   td = impute.knn(as.matrix(td),k= ceiling(nrow(td)/2))$data
    #   Cor <-cor(td, use ="pairwise.complete.obs",method="pearson")
    #   CorData <- cbind(colnames(Cor),Cor)
    #   write.table(CorData,file=paste(NetworkPath,"Correlation.csv",sep=""),sep=",",na=" ",row.names=FALSE, col.names = TRUE)
    #   res1 <- cor.mtest(td, conf.level = 0.95)
    #   print(Cor)
    #   print("--------------------------------")
    #   print(res1)
    #   print("error over!")
    # })
    Cor <-cor(t(LogData), use ="pairwise.complete.obs",method="pearson")
    CorData <- cbind(colnames(Cor),Cor)
    write.table(CorData,file=paste(NetworkPath,"Correlation.csv",sep=""),sep=",",na=" ",row.names=FALSE, col.names = TRUE)     # 输出指定到文件夹
    ttt <- try(res1 <- cor.mtest(t(LogData), conf.level = 0.95),silent = TRUE)  #可设置置信区间 下文p.mat = res1$p #19.07.11更新
    if("try-error" %in% class(ttt)){
      td = t(LogData)
      library(impute)
      td = impute.knn(as.matrix(td),k= ceiling(nrow(td)/2))$data
      res1 <- cor.mtest(td, conf.level = 0.95)
    }else{
      res1 <- cor.mtest(t(LogData), conf.level = 0.95)
    }


    # 获得相关矩阵的下三角元素
    # Get lower triangle of the correlation matrix
    get_lower_tri<-function(cormat){
      cormat[upper.tri(cormat)] <- NA #上三角lower.tri(cormat)
      return(cormat)
    }
    Cor2 <- get_lower_tri(Cor)
    P2 <- get_lower_tri(res1$p)
    colnames(P2)<- colnames(Cor2)
    rownames(P2) <-rownames(Cor)
    
    correlation_data1 <- melt(Cor2,id =c(colnames(Cor2),rownames(Cor2)),variable.name = "group", value.name = "r",na.rm = TRUE)
    correlation_data2 <- melt(P2,id =c(colnames(P2),rownames(P2)),variable.name = "group", value.name = "P value",na.rm = TRUE)
    correlation_data <- cbind(correlation_data1,correlation_data2)[,c(1,2,3,6)]
    colnames(correlation_data) <- c("Metabolite1","Metabolite2","Coefficient","P value")
    #新增两列用于CytoScape画边的颜色（LABEL）及粗细（ABS）*************************************
    correlation_data$ABS <- abs(correlation_data$Coefficient)
    myedge <- function(x){
      if (x>0) {
        return("pos")
      } else {
        return("neg")
      }
    }
      print("correlation_data")
      #print(correlation_data)
    correlation_data$Correlation<-unlist(lapply(correlation_data$Coefficient, myedge))
    write.table(correlation_data,paste(NetworkPath,"network.xls",sep = ""),row.names = FALSE,quote = FALSE,sep = "\t")
    network <- correlation_data[correlation_data$`P value`<0.05&correlation_data$ABS>0.8 & correlation_data$ABS<1,]
    
    max_nchar <- max(nchar(rownames(CorData)))
    if (nrow(network) > 0){
      write.table(network,file=paste(NetworkPath,"network.txt",sep = ""),sep="\t",quote = FALSE,row.names = FALSE)
      #network_auto
      #network对应的数据结构为graph, 通常用大写字母G表示，顶点的英文为vertex, 用大写字母V表示，边的英文为edge, 用大写字母E表示
      set.seed(1)
      egdes.col <- c("#fa0000", "#0000fa")
      network$numb <- ifelse(network$Correlation=="pos",1 ,2)
      
      graph <- graph_from_data_frame(network, directed = F)
      l <-layout.fruchterman.reingold(graph)
      outdegree <- sort(igraph::degree(graph), decreasing = T)
      outdegree <- data.frame(Metabolites = names(outdegree), degree = outdegree)
      write.table(outdegree, file = paste0(NetworkPath,"degree.xls"), sep="\t", row.names = FALSE, quote = FALSE)
      
      # 为node与edge设置虚拟degree与abs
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
  #print(head(network))
  print("###########################")
      #node2col
      database <- read.table("/database/metabolome/code_Version2/Extract/metabo_HMDB_database.txt",sep="\t",header = T,na.strings = "NA",strip.white = TRUE,stringsAsFactors = F,quote = "",fileEncoding = "UTF-8")
      database$name <- tolower(database$name)
      colnames(database)[1] <- "lowername"
      mymeta <- unique(c(as.vector(network$Metabolite1),as.vector(network$Metabolite2)))
      #print(mymeta)
      mymeta <- data.frame(meta = mymeta,lowername = tolower(mymeta))
      #print(mymeta)
      ###  meta、lowername、KEGG.ID、HMDB、CellularLocations、SuperClass、Class、SubClass、DirectParent
      mymeta <- left_join(mymeta,database,by ="lowername")
      mymeta <- left_join(mymeta,database0,by ="lowername")
      ### 将自己的数据与数据库进行连接，从而实现对项目数据的注释嫁接！
      #print(mymeta)
      mymeta <- mymeta[,c("meta","Class.y","SuperClass.y","SubClass.y","DirectParent.y")]
      #mymeta <- mymeta[,-c(2:5)]
      ###  meta、、、SuperClass、Class、SubClass、DirectParent
      #此处为注释好的数据
      #print(mymeta)
      colnames(mymeta) = c("meta","Class","SuperClass","SubClass","DirectParent")
      print("meta print over")
      mymeta$Class[is.na(mymeta$Class)] <- "Undefined"
      mymeta$Class[mymeta$Class ==""] <- "Undefined"
      mymeta$Class[mymeta$Class =="Not classified"] <- "Undefined"
      #以description匹配HMDB,C号化合物分类，亚细胞定位
      #database11 <- read.table("E:\\commoncodes\\HMDB\\Class_Subcellular_database.txt",sep="\t",header = T,na.strings = "NA",strip.white = TRUE,stringsAsFactors = F,quote = "",fileEncoding = "UTF-8")
      #aa <-  sort(unique(database11$SuperClass))
      # superclass_all
      class_all <- c("Amino acids","Peptidomimetics","Indoles","Benzenoids","Bile acids",
                     "Carbohydrates","Amines","Phenols","Hydroxy acids",
                     "Cinnamic acids and derivatives","Fatty acids","Dicarboxylic acids",
                     "Furoic acid","Keto acids","Tricarboxylic acids","Purine nucleotides",
                     "5'-deoxyribonucleosides","Alcohols and polyols",
                     "Phenylpropanoic acids","Pyridines","Pyrroles","Phenylpyruvic acids",
                     "Pyrimidines","Flavin nucleotides","Dinucleotides",
                     "Pyridines and derivatives","Tetrapyrroles","Arylsulfates",
                     "Quinolines and derivatives","Pteridines","Corrinoids",
                     "Quaternary ammonium salts","Aminoxides",
                     "Organosulfonic acids and derivatives","Isoflavonoids","Azoles",
                     "Fatty acyl","Carboximidic acids","Organooxygen compounds",
                     "Quinic acids and derivatives")
      #class_all <- c("Acetylides","Alkaloids and derivatives","Benzenoids",
      #               "Homogeneous metal compounds","Homogeneous non-metal compounds",
      #               "Hydrocarbon derivatives","Hydrocarbons","Inorganic compounds",
      #               "Lignans, neolignans and related compounds",
      #               "Lipids and lipid-like molecules","Miscellaneous inorganic compounds",
      #               "Mixed metal/non-metal compounds",
      #               "Not classified","Nucleosides, nucleotides, and analogues",
      #               "Organic 1,3-dipolar compounds","Organic acids and derivatives",
      #               "Organic compounds","Organic nitrogen compounds",
      #               "Organic oxygen compounds","Organic Polymers","Organic salts",
      #               "Organohalogen compounds","Organoheterocyclic compounds",
      #               "Organometallic compounds","Organonitrogen compounds",
      #               "Organooxygen compounds","Organophosphorus compounds",
      #               "Organosulfur compounds","Phenylpropanoids and polyketides",
      #               "Undefined")
      colpalette <- c("#1d953f", "#102b6a", "#c77eb5", "#ffce7b", "#2585a6", "purple", "#e0861a", "#d71345", "#6b473c", "#78a355", "#fdb933", "#5e7c85", "#411445", "#c37e00", "#bed742", "#009ad6", "#9d9087", "#aa2116", "#225a1f", "#f3715c", "#7bbfea", "#dbce8f", "#f8aba6", "#778899", "#2F4F4F", "#2E8B57", "#8B6969", "#EE2C2C", "#6495ED", "#87CEEB", "#0000CD", "#63B8FF", "#006400", "#00FF7F", "#9400D3", "#FFAEB9", "#8B5A2B", "#FFFF00", "#BDB76B", "#FF1493")
      class_col <- data.frame(Class = class_all,color = c(colpalette[1:(length(class_all)-1)],"grey"))
      row.names(class_col) <- class_col$Class
      mymeta$color <-  class_col[mymeta$Class,]$color
      mymeta_out <- mymeta[order(mymeta$Class),]
      write.table(mymeta_out, file = paste0(NetworkPath,"mynetcol.xls"), sep="\t", row.names = FALSE, quote = FALSE,na = "")
      rownames(mymeta) <- mymeta$meta
      netmeta <- V(graph)$name
      mycol <- c()
      for (i in 1:length(netmeta)) {
        mycol <- c(mycol, as.vector(mymeta[netmeta[i],6]))
      }
      mycol_bar <- filter(class_col,color %in% unique(mycol))
      legend.nm <- unique(as.character(mycol_bar$Class))
      #print(head(mycol_bar))
      #print(legend.nm)
      print("-----------------------legend---------")
      uniq.cols <- unique(as.character(mycol_bar$color))

      Degree <- virtual_DE(x=igraph::degree(graph), Type = "D")
      ABS <- virtual_DE(x=E(graph)$ABS, Type = "A")
      V(graph)$color <- mycol
      V(graph)$size <- Degree$Virtual
      V(graph)$frame.color <- NA  #不显示点边框
      V(graph)$shape <- "circle"
      V(graph)$label.color <- "black"
      V(graph)$label.cex <- 0.5
      V(graph)$label.dist <- 0 # 标签与顶点中心的距离
      V(graph)$label.degree <- -pi/2 # 标签相对于顶点的位置(0,pi,pi/2,-pi/2)
      V(graph)$label.family <- "sans"
      E(graph)$width <- ABS$Virtual
      E(graph)$color <- egdes.col[E(graph)$numb]

      if(nrow(network) < 20){
        wd <- 18
        ht <- 15
      }else if(nrow(network) < 40){
        wd <- 28
        ht <- 25
      }else{
        wd <- 40
        ht <- 38
      }
      print("绘图中-------------------------1")
      wd <- wd + max_nchar * 0.1
      png(paste0(NetworkPath,"network.png"), width = wd, height = ht, units = "cm", res = 300)
      par(mar=c(.1,.1,.1,.1), cex = 1)
      plot.igraph(graph, layout=l,xlim = c(-1.2,1.5),ylim = c(-1.5,1.2))
      legend('bottomright',legend =  legend.nm ,col = uniq.cols,pch=16,cex = 1.2,title = "class",bty = "n")
      dev.off()
      
      pdf(paste0(NetworkPath,"network.pdf"), width = wd/2.54, height = ht/2.54)
      par(mar=c(.1,.1,.1,.1), cex = 1)
      plot.igraph(graph, layout=l,xlim = c(-1.2,1.2),ylim = c(-1.2,1.2))
      legend('bottomright',legend =  legend.nm ,col = uniq.cols,pch=16,cex =1.2,title = "class",bty = "n")
      dev.off()
      while (!is.null(dev.list()))  dev.off() 
      #network done
      if (nrow(network) <41000){
        P3 <- as.data.frame(P2)
        P3$lowername <-  tolower(rownames(P3))
        #P4 <- left_join(P3,database0[,c(1,2)],by ="lowername")
        P4 <- left_join(P3,database0[,c("lowername","Class")],by ="lowername")
        #print(P3)
        print("$$$$$$$$$$$$$$$$$$$$$$")
        #print(P4)
        P5 <- data.frame(name = rownames(P3),Class = P4$Class)
        P5$Class <- as.character(P5$Class)
        P5$Class <- ifelse(P5$Class ==""|is.na(P5$Class)|P5$Class =="Not classified","Undefined", P5$Class)
        Classinfo <- P5
        circle_data <- as.data.frame(network[,1:3])
        circle_data$Class1 <- Classinfo$Class[match(circle_data$Metabolite1, Classinfo$name)]
        circle_data$Class2 <- Classinfo$Class[match(circle_data$Metabolite2, Classinfo$name)]
        colnames(circle_data)[3] <- "r"
        circle_data$r <- as.numeric(as.vector(circle_data$r))
        circle_data$Metabolite1 <-as.character(circle_data$Metabolite1)
        circle_data$Metabolite2 <-as.character(circle_data$Metabolite2)
        circle_data$Class1 <-as.character(circle_data$Class1)
        circle_data$Class2 <-as.character(circle_data$Class2)
        
        #自定义自相关和相关颜色
        circle_dat <- circle_data
        circle_dat <- circle_dat[order(circle_dat$Class1),]
        circle_dat$type <- as.character(class_col[circle_dat$Class1,]$color)  ##74787c
        circle_dat$type <-  ifelse(circle_dat$Class1 != circle_dat$Class2,"#9d9087", circle_dat$type)
        grid_col <- as.vector(class_col[unique(c(circle_dat$Class1,circle_dat$Class2)),]$color)
        circle_dat <- circle_dat[,c(1,2,4,5,3,6)]
        
        circlize_plot <- function(){
          circos.par(gap.after = c(rep(8, length(unique(c(circle_dat[[3]],circle_dat[[4]]))))))  # 表示元素之间的间隙为8个单位
          chordDiagram(circle_dat[,3:5], col = circle_dat[,6],grid.col = grid_col,transparency = 0.5, 
                       annotationTrack = c("grid"), #不显示刻度
                       annotationTrackHeight =convert_height(c(0.6, 0.6), "mm")) #轨道宽度设置
          #col表示link颜色（mat对应三列1,2,col;邻接列表对应一个向量），grid.col表示外圈颜色，
          # circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
          #   xlim = get.cell.meta.data("xlim")
          #   ylim = get.cell.meta.data("ylim")
          #   sector.name = get.cell.meta.data("sector.index")
          #   sector.name = str_wrap(get.cell.meta.data("sector.index"),width = 30)
          #   circos.text(mean(xlim),ylim[1] + .2, cex= 0.4,sector.name, facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5))
          # }, bg.border = NA)
          #legend('bottomright',legend =  legend.nm ,col = uniq.cols,pch=16,cex =1.2,title = "Superclass",bty = "n")
          circos.clear() 
          
        }
        lgd_lines <- Legend(at = legend.nm, type = "points", background = "white",
                            legend_gp = gpar(col = uniq.cols), title_position = "topleft", 
                            title = "class",labels_gp = gpar(fontsize = 6),size = unit(4, "mm"))
        
        
        png(paste0(NetworkPath,"circlize.png"), width = 20,height = 15,units ="cm",res=300)
        plot.new()
        circle_size = unit(0.95, "snpc") 
        pushViewport(viewport(x = 0, y = 0.5, width = circle_size, height = circle_size,
                              just = c("left","center")))
        par(omi=c(0.5, 0.5, 0.5, 2)+0.1, new = TRUE)
        circlize_plot()
        upViewport()
        ComplexHeatmap::draw(lgd_lines, x = circle_size, just = "left")
        dev.off()
        
        pdf(paste0(NetworkPath,"circlize.pdf"), width=20/2.54, height=15/2.54)
        plot.new()
        circle_size = unit(0.95, "snpc") 
        pushViewport(viewport(x = 0, y = 0.5, width = circle_size, height = circle_size,
                              just = c("left","center")))
        par(omi=c(0.5, 0.5, 0.5, 2)+0.1, new = TRUE)
        circlize_plot()
        upViewport()
        ComplexHeatmap::draw(lgd_lines, x = circle_size, just = "left")
        dev.off()
      }else{
        cat("相关性关系对过多，无法绘制和弦图\n", file= paste(NetworkPath,"备注.txt",sep = ""),sep = "") 
      }
    }else{
      cat("不满足p小于0.05&|r|大于0.8\n", file= paste(NetworkPath,"备注.txt",sep = ""),sep = "")
    }
    if(nrow(Data) > 4){
      # CorrPlot
      
      pic_width <- (nrow(CorData) + max_nchar) / 2.5
      if(pic_width < 15) pic_width <- 15
      
      extra_height <- 2
      if(max_nchar %in% nchar(rownames(corrplot(Cor,type="lower",order="hclust"))[1:3])) extra_height <- extra_height + max_nchar * 0.1
      if(nrow(Data) > 50 & max(nchar(rownames(corrplot(Cor,type="lower",order="hclust"))[1:10])) > 45) extra_height <- 2 + max_nchar * 0.2
      if(nrow(Data) > 200) extra_height <- 2 + max_nchar * 0.3
      png(filename = paste0(NetworkPath,"CorrPlot.png"), width = pic_width, height = pic_width + extra_height, units = "cm",res = 300)
      corrplot(Cor,type="lower",method="circle",order="hclust",col = col1(10),tl.cex=0.8,mar = c(0, 1, 1, 0),
               cl.cex = pic_width/25,tl.srt=45,tl.col="black",p.mat = res1$p,sig.level = 0.05,insig = "blank")
      dev.off()
      
      pdf(file = paste0(NetworkPath,"CorrPlot.pdf"), width = pic_width/2.54, height = (pic_width + extra_height)/2.54)
      corrplot(Cor,type="lower",method="circle",order="hclust",col = col1(10),tl.cex=0.8,mar = c(0, 1, 1, 0),
               cl.cex = pic_width/25,tl.srt=45,tl.col="black",p.mat = res1$p,sig.level = 0.05,insig = "blank")  
      dev.off()
      while (!is.null(dev.list()))  dev.off() 
      
      
      P<-res1$p
      wl <- ncol(Cor)
      if (wl < 50 ){
        ww =25
        tlcex= 0.8
        clcex = 1 
      }else if (wl >= 50 & wl < 200 ){
        ww =45
        tlcex= 0.7
        clcex = 2
      }else if(wl > 500 ){
        ww =190
        tlcex= 0.4
        clcex = 6
      }else{
        ww = 0.38*wl
        tlcex= 0.5
        clcex= 3.5
      }
      
      pdf(file =paste(NetworkPath,"Cor_heatmap.pdf",sep = ""),width = ww/2.54,height = ww/2.54) 
      plot3 <- dev.cur()
      png(filename =paste(NetworkPath,"Cor_heatmap.png",sep = ""),width = ww,height = ww,units ="cm",bg="white",res=300) 
      dev.control("enable")
      par(mar=c(15,15,5,8)+0.2,font.lab=2,cex.axis=1,cex.lab=1,font=2,cex=1)  
      corrplot(Cor,type="full",method="square",col =col2(200),order="hclust",hclust.method = "average",addrect = 3,tl.cex=tlcex,tl.col="black",tl.pos="lt",cl.cex=clcex,mar=c(2,2,1,2))
      dev.copy(which= plot3)   #记录pdf设备  #复制来自png设备的图片到pdf
      dev.off()
      dev.off()
      
    }else{
      cat("", file= paste0(NetworkPath,"差异物过少无相关性图.txt"), append = TRUE)
    }
  }else{
      cat("", file= paste0(NetworkPath,"差异物过少相关性无意义.txt"), append = TRUE)
  }
#  }    for(i in 1:length(ionlist)) {
}


print("cor progress over!!")
