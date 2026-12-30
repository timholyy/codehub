# 载入程序包
library(actuar)
library(TeachingDemos) 
library(VennDiagram)
library(openxlsx)
library(dplyr)
library(plyr)
library(ggplot2)
library(gtable)
library(grid)
library(cowplot)
library(RColorBrewer)
suppressMessages(library(foreach))
suppressMessages(library(doSNOW))
suppressMessages(library(doParallel))
library(xml2)
library(httr)
library(jsonlite)
library(rvest)
library(RCurl)
library(FactoMineR)
library(car)
library(WGCNA)
library(getopt)
library(plotrix)
library(lemon)
library(impute)
library(myplot)
library(Mfuzz)
library(stringr)
library(plotly)
library(htmlwidgets)
library(ggpubr)
library(ggrepel)
library(igraph)
library(RSQLite)

spec <- matrix(
  c("input.path",  "i", 1, "character", "路径,必填",
    "fc", "f", 2, "double",  "差异倍数（不填默认是2）",
    "wgcna",  "w", 2, "character",  "要做WGCNA填写w",
    "database", "d", 2, "character", "数据库（不填默认是uniprot，填e代表emsenmble数据库，填n代表自建库），如果是uniprot不填就好了",
    "help",   "h", 0, "logical",  "This is Help!"),
  byrow=TRUE, ncol=5)
opt <- getopt(spec=spec)
if ( !is.null(opt$help) || is.null(opt$input.path)) {
  cat(getopt(spec, usage=TRUE))
  q(status=1)
}
path <- opt$input.path
#path <- "C:\\Users\\wwu.APTDC\\Desktop\\test\\DIA\\2"
setwd(path)
fc <- ifelse(is.null(opt$fc), 1.5, opt$fc)
database <- ifelse(is.null(opt$database), "uniprot", opt$database)
w <- ifelse(is.null(opt$wgcna), FALSE, TRUE)


#需要创建的文件夹，并返回变量
createdir <- function(x){
  if(!dir.exists(x))
    dir.create(x)
  return(x)
}

path.evaluation <- createdir(str_c(path, '/Evaluation'))
system("rm sample_protein_group.xls")

#读入蛋白文件
xfile <- dir(pattern = "xlsx")
pro <- xfile[grep("NPX",xfile,fixed = F)]


#需要的一些函数和全局参数

sty<-createStyle(fontName = "Arial", fontSize = 10)
sty_center<-createStyle(halign="center",valign="center",wrapText=TRUE)

#在创建的excel中添加sheet，输出添加的表格的wb
creatsheets <- function(wb,sheetname,setwidths,totalrow,totalcol){
  addWorksheet(wb, sheetname,gridLines = TRUE)
  addStyle(wb, sheet=sheetname, sty, rows = 1:(totalrow+1), cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheet=sheetname, sty_center, rows = 1, cols = 1:totalcol, gridExpand = TRUE,stack=TRUE)
  setRowHeights(wb, sheet=sheetname, rows=1, heights=38.25)
  setColWidths(wb,sheet = sheetname,cols =1:totalcol ,widths = setwidths)
}

##定义组合函数
ggplot2.two_y_axis <- function(g1, g2) {
  g1 <- ggplotGrob(g1)
  g2 <- ggplotGrob(g2)
  # Get the location of the plot panel in g1.
  # These are used later when transformed elements of g2 are put back into g1
  pp <- c(subset(g1$layout, name == 'panel-1-1', se = t:r))
  # Overlap panel for second plot on that of the first plot
  a <- g2$grobs[[which(g2$layout$name == 'panel')]]
  a$children[[1]]$children[[1]][["x"]] <- unit(0, 'npc')
  a$children[[1]]$children[[1]][["y"]] <- unit(0, 'npc')
  a$children[[1]]$children[[1]][["width"]] <- unit(0, 'npc')
  a$children[[1]]$children[[1]][["height"]] <- unit(0, 'npc')
  g1 <- gtable_add_grob(g1, a, pp$t, pp$l, pp$b, pp$l)
  # Taken from the cowplot package:
  # https://github.com/wilkelab/cowplot/blob/master/R/switch_axis.R 
  hinvert_title_grob <- function(grob){
    # Swap the widths
    widths <- grob$widths
    grob$widths[1] <- widths[3]
    grob$widths[3] <- widths[1]
    grob$vp[[1]]$layout$widths[1] <- widths[3]
    grob$vp[[1]]$layout$widths[3] <- widths[1]
    
    # Fix the justification
    grob$children[[1]]$hjust <- 1 - grob$children[[1]]$hjust 
    grob$children[[1]]$vjust <- 1 - grob$children[[1]]$vjust 
    grob$children[[1]]$x <- unit(1, 'npc') - grob$children[[1]]$x
    grob
  }
  # Get the y axis title from g2
  index <- which(g2$layout$name == 'ylab-l') # Which grob contains the y axis title?
  ylab <- g2$grobs[[index]]        # Extract that grob
  ylab <- hinvert_title_grob(ylab)     # Swap margins and fix justifications
  # Put the transformed label on the right side of g1
  g1 <- gtable_add_cols(g1, g2$widths[g2$layout[index, ]$l], pp$r)
  g1 <- gtable_add_grob(g1, ylab, pp$t, pp$r + 1, pp$b, pp$r + 1, clip = 'off', name = 'ylab-r')
  # Get the y axis from g2 (axis line, tick marks, and tick mark labels)
  index <- which(g2$layout$name == 'axis-l')  # Which grob
  yaxis <- g2$grobs[[index]]          # Extract the grob
  # First, move the axis line to the left
  yaxis$children[[1]]$x <- unit.c(unit(0, 'npc'), unit(0, 'npc'))
  # Second, swap tick marks and tick mark labels
  ticks <- yaxis$children[[2]]
  ticks$widths <- rev(ticks$widths)
  ticks$grobs <- rev(ticks$grobs)
  # Third, move the tick marks
  ticks$grobs[[1]]$x <- ticks$grobs[[1]]$x - unit(1, 'npc') + unit(3, 'pt')
  # Fourth, swap margins and fix justifications for the tick mark labels
  ticks$grobs[[2]] <- hinvert_title_grob(ticks$grobs[[2]])
  # Fifth, put ticks back into yaxis
  yaxis$children[[2]] <- ticks
  # Put the transformed yaxis on the right side of g1
  g1 <- gtable_add_cols(g1, g2$widths[g2$layout[index, ]$l], pp$r)
  g1 <- gtable_add_grob(g1, yaxis, pp$t, pp$r + 1, pp$b, pp$r + 1, clip = 'off', name = 'axis-r')
  grid.newpage()
  grid.draw(g1)
}

#需要创建的文件夹，并返回变量
createdir <- function(x){
  if(!dir.exists(x))
    dir.create(x)
  return(x)
}

path_excel <- createdir(paste0(getwd(), '/质谱鉴定和定量结果'))

#读取标记名对应的样品名
samples<-read.table('samples.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)
if(ncol(samples) != 3){
  print("samples.txt need three columns!")  #如果不是三列，就会停止
  stop()
}
rownames(samples) <- samples[,2]

# 生成附件1_蛋白鉴定列表
Protable <- read.xlsx(pro,sheet = 1)
Proteins <- data.frame(t(Protable[3:nrow(Protable),]))
Proteins <- Proteins[c(-1,-nrow(Proteins)),]
colnames(Proteins) <- Protable[3:(nrow(Protable)-2),1]

#提取强度值
LFQ <- c(1:nrow(Proteins))   #将标记名变为变量名
LFQnames <- c("LFQ")        #3变量名
for (i in 1:nrow(samples)) {
  Q1 <- Proteins[,colnames(Proteins) %in% samples[i,1]]
  LFQ <- data.frame(LFQ,Q1,stringsAsFactors=FALSE,check.names=F)
  LFQnames[i+1] <- as.character(samples[i,2])
}
colnames(LFQ) <- LFQnames
LFQ <- subset(LFQ,select = -LFQ)
LFQ[LFQ=='Filtered'] <- NA
LFQ[LFQ=='NaN'] <- NA
LFQ <- data.frame(apply(LFQ, 2,as.numeric),stringsAsFactors=FALSE,check.names=F)

#处理部分空值
LOD <- as.numeric(as.character(Proteins[,ncol(Proteins)-2]))
 for ( i in 1:nrow(LFQ) ){
   LFQ[i,which(LFQ[i,] < LOD[i])] = NA
 }
LFQ <- 2^LFQ

Proteins <- data.frame(Assay = as.character(Proteins[,1]), 'Uniprot ID' = as.character(Proteins[,2]), OlinkID = as.character(Proteins[,3]), LFQ, check.names = FALSE)

#uniprot数据库进行查库增加蛋白名称和基因名, ensemble数据库增加蛋白名称和基因名
if(database == "uniprot"){
  #提取function
  myfunctions <- data.frame(protein = "uniprotid", proname = "protein name", gene = "gene", func = "function", stringsAsFactors = F)
  con <- dbConnect(SQLite(), "/database/uniprot/uniprot.db")
  for (p in Proteins[,2]) {
    res <- dbSendQuery(con, paste0("SELECT * FROM uniprot WHERE Entry='", p, "'"))
    a <- dbFetch(res)
    dbClearResult(res)
    if(nrow(a) == 0){
      oneresult <- data.frame(protein = p, proname = "", gene = "", func = "", stringsAsFactors = F)
    }else{
      oneresult <- data.frame(protein = p, proname = a$Protein_names, gene = a$Gene_names, func = a$Function, stringsAsFactors = F)
    }
    myfunctions <- rbind(myfunctions,oneresult)
  }
  dbDisconnect(con)
  myfunctions <- myfunctions[-1,]
  new_protein <- data.frame(Protein = as.character(Proteins$`Uniprot ID`),  "Gene Name" = as.character(Proteins$Assay), "Protein Name" = as.character(myfunctions$proname), 
                            "Olink ID" = as.character(Proteins$OlinkID), LFQ, stringsAsFactors=FALSE, check.names=FALSE)
}

#将定量值之前的长度写入文本文件中，以便进行后续 概述_鉴定与定量总览.xlsx中鉴定总览的sheet的标色
fixlength <- ncol(new_protein) - ncol(LFQ)
write.table(fixlength,"fixlength.txt",row.names=F,col.names=F,quote=F)

#字符太大无法写入excel单元格的处理,截取32000个字符写入单元格，如果有太长会输出txt文件
longstr<-FALSE
new_protein_longstr<-new_protein
for(i in 1:nrow(new_protein)){
  for(j in 2:5){
    if(is.na(new_protein[i,j]) || new_protein[i,j] == "")
      next()
    if(nchar(new_protein[i,j])>32000){
      new_protein[i,j]<-substr(new_protein[i,j],1,32000)
      longstr<-TRUE
    }
  }
}
if(longstr){
  write.table(new_protein_longstr,"附件1_蛋白质鉴定列表.txt",row.names=FALSE,col.names=TRUE,sep="\t")
}

wb <- createWorkbook() # 创建excel工作簿
setwidths <- c(rep(12.43, fixlength), rep(12.75, ncol(new_protein) - fixlength))
creatsheets(wb,"proteinGroups",setwidths,nrow(new_protein),ncol(new_protein))
addStyle(wb,"proteinGroups",createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
addStyle(wb,"proteinGroups",createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):ncol(new_protein), gridExpand = TRUE,stack=TRUE)
addStyle(wb, "proteinGroups", createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(new_protein), gridExpand = TRUE,stack=TRUE)
writeData(wb,sheet="proteinGroups",new_protein,colNames=TRUE,rowNames=FALSE)
saveWorkbook(wb,paste(path_excel,"/附件1_蛋白质鉴定列表.xlsx",sep=""),overwrite =TRUE)

write.table(new_protein[,1],"all_list.txt",row.names=F,col.names=F,quote=F)

#形成sample_protein_group.xls这个文件和蛋白鉴定数量柱状图
LFQ.temp <- LFQ[,samples[which(samples[,3] != "QC"),2]]
group.sum <- data.frame(colnames(LFQ.temp),apply(LFQ.temp, 2, function(x){
  return(sum(!is.na(x)))
}),stringsAsFactors = FALSE)
wb <- createWorkbook() # 创建excel工作簿
addWorksheet(wb, "sheet1",gridLines = TRUE)
writeData(wb,sheet="sheet1",group.sum,colNames=FALSE,rowNames=FALSE)
saveWorkbook(wb,"sample_protein_group.xls",overwrite =TRUE)

col_dict <- c("#473C8B","#EE4000","#FFA500","#00A08A","#F98400","#85D4E3","#F4B5BD","#9C964A","#CDC08C","#FAD77B",
              "#E6A0C4","#C6CDF7","#D8A499","#7294D4","#009540","#34a7e2", "#ba1723",
              "#f6b130","#94c221")
bardata <- data.frame(samples = colnames(LFQ.temp), count = unlist(apply(LFQ.temp, 2, function(x){return(sum(!is.na(x)))})),
                      type = samples[colnames(LFQ.temp),3],class = "Identified Protein Groups",stringsAsFactors = FALSE)
bardata$type <- factor(bardata$type, levels = unique(bardata$type))
p1 <- ggplot(bardata, aes(x = samples, y = count, fill = type)) +
  geom_bar(stat = "identity", width = 0.6)+
  theme_bw()+
  scale_fill_manual(values = col_dict[1:length(unique(bardata$type))])+
  labs(y = "Protein Groups")+
  theme(axis.title.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.text = element_text(size = 15),
        legend.position = "none")+
  scale_y_continuous(expand = c(0,0),limits = c(0, max(bardata$count)*1.2))+
  facet_grid(cols = vars(class), scales = "free", space = "free")+
  geom_hline(yintercept = max(bardata$count)/2, linetype = 2, size = 0.8)
plot_row <- plot_grid(p1)
legend <- get_legend(
  p1 + guides(color = guide_legend(nrow = 1)) +
    theme(legend.position = "bottom",
          legend.title = element_blank())
)

p <- plot_grid(plot_row, legend,ncol = 1,rel_heights = c(1, 0.1))
ggsave(filename = str_c(path, '/Evaluation/statistics.png'), plot = p,
       device = "png",width = 22,height = 16,units ="cm",,bg="white", dpi=300)
ggsave(str_c(path, '/Evaluation/statistics.pdf'),plot = p,device = "pdf",width = 10,height = 8)

#绘制总蛋白热图
data <- LFQ
rownames(data) <- new_protein$Protein
data_mat <- as.data.frame(data[!rowSums(is.na(data))==ncol(data),])

sample_label<-setNames(samples[,3],
                       nm = colnames(data_mat))
sample_label<-as.factor(sample_label)
col_dict <- c("#00A08A","#F98400","#85D4E3","#F4B5BD","#9C964A","#CDC08C","#FAD77B",
              "#E6A0C4","#C6CDF7","#D8A499","#7294D4","#009540","#34a7e2", "#ba1723",
              "#f6b130","#94c221","#899DA4", "#C93312", "#FAEFD1", "#DC863B","#F3DF6C", 
              "#CEAB07", "#D5D5D3", "#24281A","#D8B70A", "#02401B", "#A2A475", "#81A88D", 
              "#972D15")[1:length(unique(sample_label))]
annotC_df<-data.frame("group"=samples[,3])
anno_col<-list(group = setNames(col_dict,nm = levels(sample_label)))
expression_data<-as.data.frame(data_mat[!rowSums(is.na(data_mat))==ncol(data_mat),])
rownames(expression_data) <- data$PG.ProteinAccessions
annotC_df<-data.frame("group"=as.vector(sample_label))
anno_col<-list(group = setNames(col_dict,nm = levels(sample_label)))
expression_data<-as.matrix(data_mat[!rowSums(is.na(data_mat))==ncol(data_mat),])
expression_data[is.na(expression_data)]<-1

library(ComplexHeatmap)
heatmap_plot<-function(data,main){
  ha<-HeatmapAnnotation(df = annotC_df,
                        col = anno_col)
  ht<-Heatmap(data,top_annotation = ha,
              cluster_rows = T,
              cluster_columns = T,
              show_row_names = F,
              show_column_names = T,
              na_col = "white",
              column_title = main,
              heatmap_legend_param = list(direction = "vertical",
                                          title = "", 
                                          at = c(50, 10, 15),
                                          labels = c("5", "10", "15")),
              #use_raster = FALSE,
              col = circlize::colorRamp2(c(0,3.75,7.5,11.25,15),
                                         c("#FFFFFF","#160760","#22b7e3","#48882e", "#efcf3c")),
  )
  draw(ht, heatmap_legend_side = "left"#,legend_height = unit(10, "cm")
  )
}

  png(filename = paste0(path, "/Evaluation/Heatmap.png"),width = 40,height = 25,units = "cm",res = 300)
  p <- heatmap_plot(log2(expression_data),
                    main = ""#Expression Matrix",
  )
  p
  dev.off()

  pdf(paste0(path, "/Evaluation/Heatmap.pdf"),width = 20,height = 12)
  p
  dev.off()
  
#蛋白强度分布箱线图绘制
  protein.abundance <- new_protein[,samples[,2]] %>% log2()
  protein.abundance.plot <- data.frame(sample = "a", abundance=0, Group="A",stringsAsFactors = FALSE)
  for (i in 1:ncol(protein.abundance)) {
    one.sample <- data.frame(sample=colnames(protein.abundance)[i], abundance=protein.abundance[,i],
                             Group=samples[which(samples[,2]==colnames(protein.abundance)[i]),3], stringsAsFactors = FALSE)
    protein.abundance.plot <- rbind(protein.abundance.plot, one.sample)
  }
  protein.abundance.plot <- protein.abundance.plot[-1,]
  protein.abundance.plot$Group <- factor(protein.abundance.plot$Group, levels = unique(samples[,3]))
  protein.abundance.plot$class <- colnames(Protable)[1]
  p <- ggplot(data = protein.abundance.plot, aes(x = sample, y = abundance, fill = Group)) +
    geom_boxplot() +
    labs(x = "Samples", y = "NPX")+
    scale_fill_manual(values = col_dict[1:length(unique(protein.abundance.plot$Group))])+
    theme_bw() +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      strip.text = element_text(size = 20),
      axis.title.x = element_text(size = 15, margin = margin(0.5,0.5,0,0,"cm")),
      axis.title.y = element_text(size = 15, margin = margin(0,0.5,0,0,"cm")),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.margin = margin(0.5,1,1,1,"cm")
    )+facet_grid(cols = vars(class), scales = "free", space = "free")
  
  ggsave(filename = str_c(path, '/Evaluation/Abundance_boxplot.png'), plot = p,
         device = "png",width = 24,height = 16,units ="cm",bg="white", dpi=300)
  ggsave(str_c(path, '/Evaluation/Abundance_boxplot.pdf'),plot = p,device = "pdf",width = 12,height = 8)
  
#LOD比例柱状图绘制
  LODstat <- as.data.frame(apply(LFQ,2,function(x){length(which(is.na(x)))}))
  colnames(LODstat)[1] <- "number"
  LODstat$group <- "<LOD"
  LODstat$Sample <- rownames(LODstat)
  LODstat2 <- as.data.frame(apply(LFQ,2,function(x){nrow(LFQ)-length(which(is.na(x)))}))
  colnames(LODstat2)[1] <- "number"
  LODstat2$group <- "Valid"  
  LODstat2$Sample <- rownames(LODstat2)
  LODstat <- rbind(LODstat2, LODstat)
  LODstat$number <- as.numeric(LODstat$number)
  LODstat$group <- factor(LODstat$group,levels = c("<LOD", "Valid"))
  
  p <- ggplot(LODstat, aes(x = Sample, y = number, fill = group)) +
    geom_bar(color = "white", width = 0.9,stat = 'identity', position = 'fill') +
    labs( y = 'Frequency') +
    scale_fill_brewer(palette = "Set1")+
    scale_y_continuous(expand = c(0,0)) +
    theme_bw() + 
    theme(legend.position = "top",
          legend.title=element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          strip.text = element_text(size = 20),
          axis.title.x = element_text(size = 15, margin = margin(0.5,0.5,0,0,"cm")),
          axis.title.y = element_text(size = 15, margin = margin(0,0.5,0,0,"cm")),
          axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(filename = str_c(path, '/Evaluation/LOD_barplot.png'), plot = p,
         device = "png",width = 20,height = 16,units ="cm",bg="white", dpi=300)
  ggsave(str_c(path, '/Evaluation/LOD_barplot.pdf'),plot = p,device = "pdf",width = 10,height = 8)
  
    
  
#组间Venn绘制函数和花瓣图的函数
flower_plot <- function(sample, value, common, start, a, b, ellipse_col, 
                        circle_col = rgb(0, 162, 214, max = 255),
                        circle_text_cex = 1.5){
  par( bty = "n", ann = F, xaxt = "n", yaxt = "n", mar = c(0.01,0.01,0.01,0.01))
  plot(c(0,10),c(0,10),type="n")
  n   <- length(sample)
  deg <- 360 / n
  res <- lapply(1:n, function(t){
    draw.ellipse(x = 5 + cos((start + deg * (t - 1)) * pi / 180), 
                 y = 5 + sin((start + deg * (t - 1)) * pi / 180), 
                 col = ellipse_col[t],
                 border = ellipse_col[t],
                 a = a, b = b, angle = deg * (t - 1))
    text(x = 5 + 2.5 * cos((start + deg * (t - 1)) * pi / 180),
         y = 5 + 2.5 * sin((start + deg * (t - 1)) * pi / 180),
         value[t]
    )
    if(deg * (t - 1) < 180 && deg * (t - 1) > 0 ){
      text(x = 5 + 3.3 * cos((start + deg * (t - 1)) * pi / 180),
           y = 5 + 3.3 * sin((start + deg * (t - 1)) * pi / 180),
           sample[t],
           srt = deg * (t - 1) - start,
           adj = 1,
           cex = circle_text_cex
      )
    }else{
      text(x = 5 + 3.3 * cos((start + deg * (t - 1)) * pi / 180),
           y = 5 + 3.3 * sin((start + deg * (t - 1)) * pi / 180),
           sample[t],
           srt = deg * (t - 1) + start,
           adj = 0,
           cex = circle_text_cex
      )
    }			
  })
  draw.circle(x = 5, y = 5, r = 1.5, col = circle_col, border = circle_col)
  text(x=5,y=5, common)
}
VennPipe <- function(set,path,group,venncolor){
  margin_dis <- ifelse(max(nchar(group))>12,0.1,0.05)
  if(length(group)==2){
    venn <- venn.diagram(as.list(set),category.names=group,lwd=1,lty=2,cat.cex=2,cex=2,cat.pos=0,col=venncolor[1:length(group)],fill=venncolor[1:length(group)],cat.col=venncolor[1:length(group)],reverse=TRUE,filename =NULL,margin=0.1,na="remove",scaled=F)
  }else{
    venn <- venn.diagram(as.list(set),category.names=group,lwd=1,lty=2,cat.cex=2,cex=2,col=venncolor[1:length(group)],fill=venncolor[1:length(group)],cat.col=venncolor[1:length(group)],reverse=TRUE,filename =NULL,margin=0.1,na="remove",scaled=F)
  }
  png(filename =paste0(path,"/venn.png") ,width = ifelse(length(group)>=3,25,18),height = ifelse(length(group)>=3,25,18),units ="cm",bg="white",res=300) 
  grid.draw(venn)
  dev.off()
  
  pdf(file =paste0(path,"/venn.pdf") ,width = ifelse(length(group)>=3,15,10),height = ifelse(length(group)>=3,15,10)) 
  grid.draw(venn)
  dev.off()
  
  colnames(set) <- group
  resultout <- get.venn.partitions(as.list(set),force.unique = TRUE)
  result <- c(1:nrow(set))
  outname <- c("result")
  for (i in 1:nrow(resultout)) {
    d <- na.omit(resultout[i,"..values.."][[1]])
    ou <- ifelse(sum(as.vector(resultout[i,1:length(group)]==TRUE))==ncol(set),'overlap','uniq')
    outname <- c(outname,paste0(paste(colnames(resultout)[which(resultout[i,1:length(group)]==TRUE)],collapse = '_'),"_",ou))
    d <- c(d,rep(NA,nrow(set)-length(d)))
    result <- data.frame(result,d,stringsAsFactors = F)
  }
  names(result) <- outname
  result <- result[,-1]
  write.table(result,file=paste0(path,"/",length(group),"-Set-Venn.csv"),sep=",",na=" ",row.names = FALSE, col.names = TRUE)
}

#获取每个样品组蛋白的交集
group <- levels(as.factor(samples[,3]))
group <- group[which(tolower(group) != "qc")]
set <- data.frame(set=new_protein[,1],stringsAsFactors = F)
for (i in 1:length(group)) {
  LFQ_g<-LFQ[,samples[which(samples[,3] == group[i]),2]]
  if(!is.data.frame(LFQ_g)){
    LFQ_g<-as.data.frame(LFQ_g)
    colnames(LFQ_g) <- samples[which(samples[,3] == group[i]),2]
  }
  flag <-which(apply(LFQ_g, 1, function(x){ifelse((length(x)-sum(is.na(x)))>length(x)/2,TRUE,FALSE)})==TRUE)
  set <- data.frame(set,c(new_protein[flag,1],rep(NA,nrow(LFQ_g)-length(flag))),stringsAsFactors = F)
  colnames(set)[ncol(set)] <- group[i]
}
set <- set[,-1]
venncolor <- c("#473C8B","#EE4000","#FFA500","#458B00","#9A32CD")
if(length(group)<=5&length(group)>=2){
  VennPath_out <- paste0(path,"/Venn")
  dir.create(VennPath_out)
  VennPipe(set=set,path = VennPath_out,group = group,venncolor=venncolor)
}else if(length(group)>5){
  VennPath_out <- paste0(path,"/Venn")
  dir.create(VennPath_out)
  labels <- c()
  nums <- c()
  get.common <- c()
  for (i in 1:ncol(set)) {
    labels <- c(labels, colnames(set)[i])
    nums <- c(nums, length(setdiff(as.vector(na.omit(set[,i])),unique(unlist(apply(set[,-i], 2, function(x){return(na.omit(x))}))))))
    if(i == 1){
      get.common <- as.vector(na.omit(set[,i]))
    }else{
      get.common <- intersect(get.common, as.vector(na.omit(set[,i])))
    }
  }
  png(filename =paste0(VennPath_out,"/venn.png") ,width = 15,height = 15,units ="cm",bg="white",res=300) 
  flower_plot(labels, nums, length(get.common), 90, 0.5, 2,ellipse_col=col_dict[1:ncol(set)])
  dev.off()
  pdf(file =paste0(VennPath_out,"/venn.pdf") ,width = 10,height = 10) 
  flower_plot(labels, nums, length(get.common), 90,0.5, 2,ellipse_col=col_dict[1:ncol(set)])
  dev.off()
}
log<-list.files(getwd(),pattern="log")
file.remove(log)

temp.qc <- new_protein[,c(1, (fixlength + 1):ncol(new_protein))]
rownames(temp.qc) <- new_protein[,1]

#PCA绘图函数
# ******************************************************************************************
colpalette <- c("#1d953f", "#102b6a", "#c77eb5", "#ffce7b", "#2585a6", "purple", "#e0861a", "#d71345", "#6b473c", "#78a355", "#fdb933", "#5e7c85", "#411445", "#c37e00", "#bed742", "#009ad6", "#9d9087", "#aa2116", "#225a1f", "#f3715c", "#7bbfea", "#dbce8f", "#f8aba6", "#778899", "#2F4F4F", "#2E8B57", "#8B6969", "#EE2C2C", "#6495ED", "#87CEEB", "#0000CD", "#63B8FF", "#006400", "#00FF7F", "#9400D3", "#FFAEB9", "#8B5A2B", "#FFFF00", "#BDB76B", "#FF1493")
colpalette1 <- c("#1d953f","#102b6a")

Draw_score3d <- function(modelx = compute_pca,picname = picname,xnumb = 1,ynumb = 2,outpath = pca.path,appearance = attribute){
  print(compute_pca)
  print(attribute)
  ploMN <- getScoreMN(modelx)
  print(ploMN)
  ID <- rownames(ploMN)
  ploMN_out <- data.frame(ID,ploMN,check.names=F)
  #write.table(ploMN_out,paste0(outpath,"Score_",picname,".xls"),sep = "\t",row.names = F)
  ploMN <- as.data.frame(ploMN[,c(xnumb,ynumb)])
  xname = paste0("t[", xnumb, "] (",round(modelx@modelDF[1, "R2X"] * 100),"%)")
  yname = paste0("t[", ynumb, "] (",round(modelx@modelDF[2, "R2X"] * 100),"%)")
  
  colnames(ploMN) <- c(paste0("p",xnumb),paste0("p",ynumb))
  match_sample <- match(appearance$V2, rownames(ploMN))
  ploMN_temp <- ploMN[match_sample,]
  dat_ploMN <- data.frame(ploMN_temp, appearance, check.names = F)
  dat_ploMN$V3 = factor(dat_ploMN$V3,levels = unique(dat_ploMN$V3))
  colorss <- appearance$color
  shapess <- appearance$shape
  #uniq.cols <- unique(dat_ploMN[,c(4,6)])$color
  #uniq.pchs <- unique(dat_ploMN[,c(5,6)])$shape
  #legend.nm <- unique(as.character(dat_ploMN$group))
  #if (length(uniq.cols) > 1) {
  #    names(uniq.cols) <- legend.nm
  #}
  ###hotFisN <- (nrow(ploMN) - 1) * 2 * (nrow(ploMN )^2 - 1) / (nrow(ploMN) * nrow(ploMN) * (nrow(ploMN) - 2)) * qf(0.95, 2, nrow(ploMN) - 2)
  #xy <- as.data.frame (dataEllipse(dat_ploMN[,1],dat_ploMN[,2],levels=0.95,draw = FALSE ))
  #colnames(xy) <- c("x","y")
  #x_range <- c(-1, 1) * max(1.05*max(abs(xy$x)), 1.2*max(abs(dat_ploMN[, 1])))
  #y_range <- c(-1, 1) * max(1.05*max(abs(xy$y)), 1.2*max(abs(dat_ploMN[, 2])))
  ################################   3D pca #################
  tryCatch({
    library(scatterplot3d)
    groupvs = appearance[,c("V2","V3")]
    colnames(groupvs) = c("ID","group")
    ploMN_out = ploMN_out[,c(1:3)]
    ddd_data = left_join(ploMN_out,groupvs,by="ID")
    #colors <- rainbow(8)
    colors <- colpalette[as.numeric(ddd_data$group)]
    print(paste0(outpath,picname,".png"))
    png(file = paste0(outpath,picname,".png"),width = 26,height = 26,units = "cm",res = 300)
    #png(file = paste0(outpath,picname,".png"),width = 26,height = 25)
    scatterplot3d(ddd_data[,2:4],grid=TRUE, color = colors,box=TRUE,xlab='t[1]',ylab='t[2]',zlab='t[3]',pch = 16,cex.axis=1,cex.lab=1.5,cex.symbols=3,main = "3D pca")
    legend("topright", legend = unique(ddd_data$group),col =  unique(colors), pch = 16,inset = -0.04,xpd= TRUE , horiz=TRUE,bty='n',cex=1)
    dev.off()
    pdf(file = paste0(outpath,picname,".pdf"),width = 13,height = 13)
    scatterplot3d(ddd_data[,2:4],grid=TRUE, color = colors,box=TRUE,xlab='t[1]',ylab='t[2]',zlab='t[3]',pch = 16,cex.axis=1,cex.lab=1.5,cex.symbols=3,main = "3D pca")
    legend("topright", legend = unique(ddd_data$group),col =  unique(colors), pch = 16,inset = -0.04,xpd= TRUE , horiz=TRUE,bty='n',cex=1)
    dev.off()
  },error=function(e){print(e)})
}
##############################################################
library(ropls)
func_attribute <- function(x){
  Rshape <- rbind(unique(as.numeric(x[,2])),c(15:25,1:14)) %>% t() %>% as.data.frame()
  shapelist <- Rshape$V2[as.numeric(x[,2])]
  attribute_QC <- data.frame(x,shape = shapelist,color = colpalette[as.numeric(x[,2])],check.names = FALSE)  #sample,group,shape,col
  attribute_QC$color <- as.vector(attribute_QC$color)
  return(attribute_QC)
}

#traits信息，即分组信息 #01.07
samDF_QC <- samples[,2:3]
samDF_QC[,1] <- as.character(samDF_QC[,1])
samDF_QC[,2] <- as.character(samDF_QC[,2])
samDF_QC[,1] <- factor(samDF_QC[,1],levels = unique(samDF_QC[,1]))
samDF_QC[,2] <- factor(samDF_QC[,2],levels = unique(samDF_QC[,2]))
samDF <- dplyr::filter(samDF_QC, V3 != "QC")
samDF[,1] <- factor(samDF[,1],levels = unique(samDF[,1]))
samDF[,2] <- factor(samDF[,2],levels = unique(samDF[,2]))

#不包含QC的PCA图
attribute <- func_attribute(samDF)
temp <- temp.qc[,samples[which(samples[,3] != "QC"),2]]
temp <- temp[c(rowSums(is.na(temp))/ncol(temp))<0.5,]
xMN <- t(temp)
compute_pca <- opls(x = xMN,
                    predI = NA,     # 选择预测成分数predI，PCA and PLS(-DA)默认NA自动选择； OPLS(-DA)，通常为1 
                    orthoI = 0,     # 正交主成分数，PCA and PLS(-DA)默认为0，其他为OPLS(-DA)，仅限OPLS(-DA)设置为NA自动选择(最多九个)
                    testL = FALSE,scaleC= "standard",plotL = FALSE,crossvalI = 6) 
if (getSummaryDF(compute_pca)$pre == 1){
  compute_pca  <- opls(xMN,  predI = 2,orthoI = 0,testL = FALSE,scaleC= "standard",plotL = FALSE,crossvalI = 7)
}else{
  compute_pca  <- compute_pca
}
pca.path <- createdir(paste0(getwd(), '/PCA/'))
Draw_score3d(modelx = compute_pca,picname = "PCA",xnumb = 1,ynumb = 2,outpath = pca.path,appearance = attribute)
orgin.path <- getwd()
setwd(orgin.path)

#差异蛋白散点图函数
dot.plot <- function(dif){
  pvalue <- dif[order(dif$`t test p value`),ncol(dif)]
  x <- dif[order(dif$`t test p value`),c(1,(fixlength+1):(ncol(dif)-2))]
  x <- head(x[,-grep("average ", colnames(x))],9)
  library(grid)
  define_region <- function(row, col){ 
    viewport(layout.pos.row = row, layout.pos.col = col)
  }
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(nrow=3, ncol=3)))
  for (i in 1:nrow(x)) {
    r <- data.frame(num = unlist(x[i,2:ncol(x)]), type = samples[colnames(x)[2:ncol(x)],3], stringsAsFactors = FALSE)
    r <- na.omit(r)
    r$type <- factor(r$type, levels = unique(r$type))
    r.mean <- plyr::ddply(r, "type", function(x){mean(x[,1],na.rm=TRUE)})
    r.mean$type <- levels(r.mean$type)
    r$class <- x[i,1]
    mylabel <- ifelse(pvalue[i] < 0.001,"***",ifelse(pvalue[i] < 0.01,"**","*"))
    p1 <- ggplot(r, aes(x=type, y=num, fill=type))+
      geom_dotplot(binaxis = "y",stackdir = "center", position = "dodge",binwidth = 0.15)+
      scale_fill_manual(values=c("red", "blue"))+
      labs(x = "Groups", y = "Abundance")+
      theme_bw()+
      scale_y_continuous(limits = c(min(r$num)*0.98,max(r$num)*1.05))+
      theme(axis.title = element_blank(),
            panel.background = element_blank(),
            panel.grid = element_blank(),
            strip.text = element_text(size = 12),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            axis.title.x = element_text(size = 10),
            axis.title.y = element_blank(),
      )+
      guides(fill=guide_legend(title="Groups"))+
      facet_grid(cols = vars(class), scales = "free", space = "free")+
      geom_segment(data = r.mean, aes(x=c(1,2)-0.25,xend=c(1,2)+0.25,y=V1,yend=V1))+
      geom_segment(aes(x=1,xend=2,y=max(num)*1.02,yend=max(num)*1.02),size=1)+
      geom_text(aes(x=1.5,y=max(num)*1.03),label=mylabel)
    print(p1, vp=define_region(row=ceiling(i/3), col=ifelse(i<=3,i,ifelse(i%%3==0,3,i%%3))))
  }
}

#蛋白鉴定数量箱线图函数
iden.plot <- function(identifications, path){
  identifications$type <- factor(identifications$type, levels = unique(identifications$type))
  identifications$class <- "Number of protein identifications"
  color <- c("red", "blue")
  p <- ggplot(identifications, aes(x=type, y=count)) +
    stat_boxplot(geom = 'errorbar',colour = color, width = 0.5)+
    geom_boxplot(colour = color)+
    stat_compare_means(comparisons = list(levels(identifications$type)),method = "t.test",label = "p.signif", 
                       label.y = max(identifications$count)*1.05, size = 5)+
    stat_compare_means(method = "t.test",label = "p.format", label.y = max(identifications$count)*1.04,label.x = 1.38, size = 8)+
    geom_jitter(color=color[as.numeric(identifications$type)], size=2, alpha=0.9)+
    labs(x = "Groups", y = "Number of protein identifications") +
    theme_bw()+
    scale_y_continuous(limits = c(min(identifications$count)*0.98,max(identifications$count)*1.05))+
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      axis.line.x = element_line(size = 0.5),
      axis.line.y = element_line(size = 0.5),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title.x=element_text(size = 13,vjust = -1), 
      axis.title.y=element_text(size = 13,margin = margin(0,0.5,0,0,"cm")),
      strip.text = element_text(size = 20),
      plot.margin = unit(c(1.5,2,1.5,2),"lines")
    )+facet_grid(cols = vars(class), scales = "free", space = "free")
  
  ggsave(filename = str_c(path,'/Identifications_boxplot.png'), plot = p,
         device = "png",width = 18,height = 22,units ="cm",dpi=300)
  ggsave(str_c(path, '/Identifications_boxplot.pdf'),plot = p,device = "pdf",width = 7,height = 10)
}

# 生成附件3_蛋白质定量和差异分析列表
# ******************************************************************************************
groupVs <- read.table('groupvs.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE, stringsAsFactors = FALSE)
record <- c("group","Increased","Decreased","all")  #存储各个比较组的差异蛋白数目和各个比较组的相关系数

#不包含有无的列表（常规的）
wb <- createWorkbook()

#包含有无的列表（以防万一的）
wb1 <- createWorkbook()

#形成diff_display.png的准备数据
diff_display <- data.frame(group="group",seqs=1,col="a")

path_vol <- createdir(paste0(getwd(), '/Volcano'))
path.ratio <- createdir(paste0(getwd(), '/Ratio_distribution'))

for (i in 1:nrow(groupVs)) {
  difPath <- createdir(paste0(getwd(),"/",groupVs[i,1]))
  group1 <- unlist(strsplit(groupVs[i,1], "_vs_"))[1]
  # if(grepl("\\+",group1)){
  #   LFQ_1 <- LFQ[, filter(samples, V3 %in% strsplit(group1, "\\+")[[1]])[,2]]
  # }else{
  LFQ_1 <- LFQ[, samples[which(samples[,3] == group1),2]]
  # }
  group2 <- unlist(strsplit(groupVs[i,1], "_vs_"))[2]
  # if(grepl("\\+",group2)){
  #   LFQ_2 <- LFQ[, filter(samples, V3 %in% strsplit(group2, "\\+")[[1]])[,2]]
  # }else{
  LFQ_2 <- LFQ[, samples[which(samples[,3] == group2),2]]
  # }
  iden.num <- rbind(bardata[filter(samples,V3==group1)[,2],],bardata[filter(samples,V3==group2)[,2],])
  
  iden.plot(iden.num, difPath)
  
  quantify_flag <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE),
                             which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE))
  uniq_quantify_flag_up <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE),
                                     which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))==length(x))})==TRUE))
  uniq_quantify_flag_down <- intersect(which(apply(LFQ_1, 1, function(x){return(sum(is.na(x))==length(x))})==TRUE),
                                       which(apply(LFQ_2, 1, function(x){return(sum(is.na(x))<(length(x)/2))})==TRUE))
  uniq_quantify_flag <- c(uniq_quantify_flag_up,uniq_quantify_flag_down)
  
  dif <- data.frame(new_protein[quantify_flag,1:fixlength],LFQ_1[quantify_flag,],apply(LFQ_1[quantify_flag,],1,mean,na.rm=TRUE),
                    LFQ_2[quantify_flag,],apply(LFQ_2[quantify_flag,],1,mean,na.rm=TRUE),stringsAsFactors = F,check.names = F)
  colnames(dif)[c(fixlength+ncol(LFQ_1)+1,ncol(dif))] <- c(paste0("average ",group1),paste0("average ",group2))
  dif$foldchange <- apply(LFQ_1[quantify_flag,],1,mean,na.rm=TRUE)/apply(LFQ_2[quantify_flag,],1,mean,na.rm=TRUE)
  colnames(dif)[ncol(dif)] <- paste0(group1,"/",group2)
  
  pvalue<-c()          #用于存储p值
  if(groupVs[i,2] == "n"){
    for(j in 1:nrow(dif)){
      pvalue[j] <- t.test(LFQ_1[quantify_flag,][j,],LFQ_2[quantify_flag,][j,],paired=FALSE,var.equal = TRUE)$p.value
    }
  }else{
    for(j in 1:nrow(dif)){
      if(length(intersect(which(!is.na(LFQ_1[quantify_flag,][j,])),which(!is.na(LFQ_2[quantify_flag,][j,])))) >= 2){
        pvalue[j] <- t.test(as.numeric(LFQ_1[quantify_flag,][j,]),
                            as.numeric(LFQ_2[quantify_flag,][j,]),paired=TRUE,var.equal = TRUE)$p.value
      }else{
        pvalue[j] <- 1
      }
    }
  }
  
  dif$"t test p value" <- pvalue
  #排序
  dif1 <- subset(dif,(dif[,ncol(dif)-1]>fc|dif[,ncol(dif)-1]<(1/fc))&dif[,ncol(dif)]<0.05)
  dif1 <- dif1[order(-dif1[,ncol(dif1)-1]),]
  #绘制前9个差异蛋白的定量表达散点图
  if(nrow(dif1) > 0){
  png(filename = paste0(difPath, "/differential_expression.png"),width = 33,height = 16,units ="cm",bg="white",res=300)
  dot.plot(dif1)
  dev.off()
  pdf(file =paste0(difPath, "/differential_expression.pdf"),width = 19, height = 8)
  dot.plot(dif1)
  dev.off()
  }
  
  len1 <- nrow(subset(dif1,dif1[,ncol(dif1)-1]>fc))
  len2 <- nrow(dif1)-len1
  dif <- rbind(dif1, subset(dif,dif[,ncol(dif)-1]<=fc&dif[,ncol(dif)-1]>=(1/fc)&dif[,ncol(dif)]<0.05),subset(dif,dif[,ncol(dif)]>=0.05))
  
  #dif.annot <- finalr[dif[,1],]
  #write.table(dif.annot, paste0(difPath,"/names.xls"),row.names=FALSE,col.names=TRUE,sep="\t",quote=F)
  
  #有无
  uniq <- data.frame(new_protein[uniq_quantify_flag,1:fixlength],LFQ_1[uniq_quantify_flag,],LFQ_2[uniq_quantify_flag,],stringsAsFactors = F,check.names = F)
  
  write.table(dif1[,1], paste0(difPath,"/diff_list.txt"), row.names=F, col.names=F, quote=F) #输出diff_list
  
  #形成diff_display
  zj <- data.frame(group=rep(groupVs[i,1],4),seqs=c(sum(dif1[,ncol(dif1)-1]>10), sum(dif1[,ncol(dif1)-1]<10&dif1[,ncol(dif1)-1]>fc),
                                                    sum(dif1[,ncol(dif1)-1]>0.1&dif1[,ncol(dif1)-1]<1/fc), sum(dif1[,ncol(dif1)-1]<0.1)),
                   col=c("xu","u","d","xd"))
  diff_display <- rbind(diff_display,zj)
  
  #cluster输出
  cluster_path <- createdir(paste0(difPath,"/CLUSTER"))
  if(nrow(dif1)<2){
    write.table("差异蛋白数目少，无法进行聚类分析",paste(cluster_path,"/备注.txt",sep=""),row.names=F,col.names=F,quote=F)
  }else{
    cluster <- data.frame(ID = dif1[,1], dif1[,filter(samples, V3 %in% strsplit(group1, "\\+")[[1]])[,2]],
                          dif1[,filter(samples, V3 %in% strsplit(group2, "\\+")[[1]])[,2]], 
                          stringsAsFactors = FALSE,check.names = FALSE)
    write.table(cluster,file=paste(cluster_path,"/1.txt",sep=""),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    cluster <- matrix(as.numeric(as.matrix(cluster[,-1])),nrow=nrow(cluster),dimnames=list(dif1[,1],colnames(cluster)[-1]))
    cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
    cluster <- data.frame(ID=dif1[,1],cluster,stringsAsFactors = F,check.names = F)
    write.table(cluster,file=paste0(cluster_path,"/cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
  }
  
  #annot输出
  annot_dif <- dif1[,c(1, (ncol(dif1)-1):ncol(dif1))]
  write.table(annot_dif, paste0(difPath, "/1.txt"), sep='\t', row.names=F, col.names=T, quote=F)
  
  # Volcano plot  (判断2组样品绘制VolcanoPlot)
  # ********************************************************************************************
  logFC<-log2(dif[,ncol(dif)-1])                                                          # 倍数列名设置为FC
  PValue<-(-log10(dif$"t test p value"))                                                 # P值列名设置为Pvalue
  
  
  cols <- factor(ifelse(PValue > -log10(0.05)&abs(logFC) > log2(fc),ifelse( logFC> log2(fc),'up','down'),'unchange'),levels = c("unchange","down","up"))
  mycols <- c("up" = "red", "down" = "blue", "unchange" = "grey")
  levels(cols) <- c("unchange","down","up")
  xmax<-max(abs(logFC),na.rm = TRUE)
  volresult <- data.frame(logFC=logFC, pvalue=PValue, mcols=cols,name=rep("Volcano Plot",length(logFC)),stringsAsFactors = F)
  
  #pvalue升序排序
  increase.pvalue <- order(-volresult$pvalue)
  volresult$label <- ""
  gene.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10),2]
  pro.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10),1]
  gene.label[is.na(gene.label)|gene.label==""] <- pro.label[which(is.na(gene.label)|gene.label=="")]
  volresult$label[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="up")],10)] <- gene.label
  gene.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10),2]
  pro.label <- dif[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10),1]
  gene.label[is.na(gene.label)|gene.label==""] <- pro.label[which(is.na(gene.label)|gene.label=="")]
  volresult$label[head(increase.pvalue[which(volresult[increase.pvalue,"mcols"]=="down")],10)] <- gene.label
  
  p <- ggplot(data = volresult, aes(x = logFC, y = pvalue, color = cols))+geom_point(alpha=0.8, size = 1.5)+
    geom_text_repel(aes(x = logFC,y= pvalue,label=label),show.legend = FALSE)+
    scale_color_manual(values = mycols)+
    xlim(-xmax-1, xmax+1)+theme_bw(base_size = 18) + 
    labs(y = "-log10(p-value)", x = paste("log2(",group1,"/",group2,")",sep="")) +
    theme(axis.title = element_text(size = 12))+
    guides(colour = guide_legend(title = "Regulated Type", title.theme = element_text(size = 10), label.theme = element_text(size = 8)))+
    facet_grid(cols = vars(name), scales = "free", space = "free")
  ggsave(filename = paste0(path_vol,"/Volcano_Plot_",group1,"_vs_",group2,".png"), plot = p,
         device = "png",width = 18,height = 12,units ="cm",dpi=300)
  ggsave(paste0(path_vol,"/Volcano_Plot_",group1,"_vs_",group2,".pdf"),plot = p,device = "pdf",width = 9,height = 6)
  
  # 绘制丰度比(Ratio)分布图
  # ********************************************************************************************
  Xlim <- ceiling(max(abs(range(logFC,na.rm=TRUE))))  # 确定坐标轴范围,取整函数:ceiling()是上取; floor()是下取
  pratio <- data.frame(lab=factor(levels(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1))),levels = levels(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1)))), #横坐标
                       freq=as.vector(table(cut(logFC,seq(-Xlim,Xlim+0.1,by=0.1)))), #频数
                       type=rep("Protein Ratio Distribution",length(seq(-Xlim,Xlim+0.1,by=0.1))-1),stringsAsFactors = F)
  stick <- -Xlim 
  tmp <- -Xlim
  for (j in 1:10){
    tmp <- tmp + Xlim/5
    A<-rep(" ",Xlim*2-1)
    stick <- c(stick,A,round(tmp,1))
  }
  p <- ggplot(pratio,aes(x=lab,y=freq)) + geom_bar(stat = "identity",fill="grey",width = 0.5)+
    theme_bw()+
    labs(x=paste("log2(",group1,"/",group2,")",sep=""),y="The Number of Proteins")+
    theme(
      plot.margin = unit(c(1,2,1,2),"cm"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      axis.title.x = element_text(size = 13,vjust = -5),
      axis.title.y = element_text(size = 13,vjust = 8),
      strip.text = element_text(size = 13),
      axis.text.x = element_text(vjust = 0.25),
      axis.ticks.x = element_blank()
    ) +
    scale_y_continuous(expand = c(0, 0),limits = c(0,max(pratio$freq)*1.1))+
    scale_x_discrete(labels=stick)+
    facet_grid(cols = vars(type), scales = "free", space = "free")
  ggsave(filename = paste0(path.ratio,"/Ratio_Distribution_",group1,"_vs_",group2,".png"), plot = p,
         device = "png",width = 23,height = 12,units ="cm",dpi=300)
  ggsave(paste0(path.ratio,"/Ratio_Distribution_",group1,"_vs_",group2,".pdf"),plot = p,device = "pdf",width = 11,height = 6)
  
  #输出excel
  #标色参数
  sty1<-createStyle(fgFill="red")
  sty2<-createStyle(fgFill="#92D050")
  sheet_width <- c(rep(12, fixlength), rep(12, ncol(dif) - fixlength))
  
  #形成差异sheet
  sheetname1<-paste0(groupVs[i,1],"显著性差异分析")
  sheetname1 <- ifelse(nchar(sheetname1)>31,substr(sheetname1,1,31),sheetname1)
  creatsheets(wb,sheetname1,sheet_width,nrow(dif),ncol(dif))
  addStyle(wb,sheetname1,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname1,createStyle(fgFill = "#4682B4"), rows = 1, cols = (1:ncol(dif))[-c(1:fixlength, grep("average", colnames(dif)), ncol(dif)-1, ncol(dif))], gridExpand = TRUE,stack=TRUE)
  if(TRUE %in% grepl("average", colnames(dif)))
    addStyle(wb,sheetname1,createStyle(fgFill = "#104E8B"), rows = 1, cols = grep("average", colnames(dif)), gridExpand = TRUE,stack=TRUE)
  addStyle(wb,sheetname1,createStyle(fgFill = "#528B8B"), rows = 1, cols = (ncol(dif)-1):ncol(dif), gridExpand = TRUE,stack=TRUE)
  addStyle(wb, sheetname1, createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(dif), gridExpand = TRUE,stack=TRUE)
  #标色
  if(len1==0&len2!=0){
    addStyle(wb, sheet=sheetname1, sty2, rows = 2:(len2+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  if(len1!=0&len2==0){
    addStyle(wb, sheet=sheetname1, sty1, rows = 2:(len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  if(len1!=0&len2!=0){
    addStyle(wb, sheet=sheetname1, sty1, rows = 2:(len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
    addStyle(wb, sheet=sheetname1, sty2, rows = (len1+2):(len2+len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  #写入数据
  writeData(wb, sheet=sheetname1, dif, colNames=TRUE, rowNames=FALSE)
  
  #记录差异蛋白的一些情况
  record<-rbind(record,c(groupVs[i,1], len1, len2, len1+len2))
  
  #wb2中形成相应的sheet
  creatsheets(wb1,sheetname1,sheet_width,nrow(dif),ncol(dif))
  #标色
  if(len1==0&len2!=0){
    addStyle(wb1, sheet=sheetname1, sty2, rows = 2:(len2+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  if(len1!=0&len2==0){
    addStyle(wb1, sheet=sheetname1, sty1, rows = 2:(len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  if(len1!=0&len2!=0){
    addStyle(wb1, sheet=sheetname1, sty1, rows = 2:(len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
    addStyle(wb1, sheet=sheetname1, sty2, rows = (len1+2):(len2+len1+1), cols = length(colnames(dif))-1, gridExpand = TRUE,stack=TRUE)
  }
  #写入数据
  writeData(wb1, sheet=sheetname1, dif, colNames=TRUE, rowNames=FALSE)
  
  sheetname2<-paste0(groupVs[i,1],"有无差异分析")
  sheetname2 <- ifelse(nchar(sheetname2)>31,substr(sheetname2,1,31),sheetname2)
  sheet_width <- c(rep(12, fixlength), rep(15, ncol(uniq) - fixlength))
  creatsheets(wb1, sheetname2, sheet_width, nrow(uniq), ncol(uniq))
  
  #标色
  if(length(uniq_quantify_flag_up)==0&length(uniq_quantify_flag_down)!=0){
    addStyle(wb1, sheet=sheetname2, sty2, rows = 2:(length(uniq_quantify_flag_down)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
  }
  if(length(uniq_quantify_flag_up)!=0&length(uniq_quantify_flag_down)==0){
    addStyle(wb1, sheet=sheetname2, sty1, rows = 2:(length(uniq_quantify_flag_up)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
  }
  if(length(uniq_quantify_flag_up)!=0&length(uniq_quantify_flag_down)!=0){
    addStyle(wb1, sheet=sheetname2, sty1, rows = 2:(length(uniq_quantify_flag_up)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
    addStyle(wb1, sheet=sheetname2, sty2, rows = (length(uniq_quantify_flag_up)+2):(length(uniq_quantify_flag_down)+length(uniq_quantify_flag_up)+1), cols = 1, gridExpand = TRUE,stack=TRUE)
  }
  #写入数据
  writeData(wb1,sheet=sheetname2,uniq,colNames=TRUE,rowNames=FALSE)
}

#oneway表格生成
file_oneway <- paste0(getwd(),"/oneway.txt")
if(file.exists(file_oneway)){
  oneway<-read.table(file_oneway,header = FALSE,sep = '\t',quote = "",stringsAsFactors = FALSE)
  for (i in 1:nrow(oneway)) {
    difPath <- createdir(paste0(getwd(),"/", paste0(gsub("\\|","_",oneway[i,1]), "_oneway")))
    LFQ_v <- c(1:nrow(new_protein))
    LFQ_G <- c(1:nrow(new_protein))
    pan_num <- c(1:nrow(new_protein))
    tmp<-c(1:nrow(new_protein)) #筛选大于一半通道有值的
    g <- unlist(strsplit(oneway[i,1],"\\|",perl = TRUE))
    for (j in 1:length(g)) {
      LFQ_t<-LFQ[, samples[which(samples[,3] == g[j]),2]]
      LFQ_v <- data.frame(LFQ_v,LFQ_t,stringsAsFactors = F,check.names = F)
      LFQ_t[!is.na(LFQ_t)] <- g[j]
      LFQ_G <- data.frame(LFQ_G,LFQ_t,stringsAsFactors = F,check.names = F)
      quant_num <- apply(LFQ_t, 1, function(x){return(sum(!is.na(x)))})
      pan_num <- data.frame(pan_num,quant_num,stringsAsFactors = F,check.names = F)
      tmp <- data.frame(tmp,apply(LFQ_t, 1, function(x){return(sum(!is.na(x))>(length(x)/2))}))
    }
    LFQ_v <- LFQ_v[,-1]
    LFQ_G <- LFQ_G[,-1]
    pan_num <- pan_num[,-1]
    tmp <- tmp[,-1]
    pvalue<-c()
    post_hoc<-c()
    for (j in 1:nrow(new_protein)) {
      if(sum(pan_num[j,]>=2)>=2){
        lamp<-data.frame(x=na.omit(as.numeric(LFQ_v[j,])),A=factor(na.omit(as.character(LFQ_G[j,]))),stringsAsFactors = F,check.names = F)
        lamp.acv<-aov(x~A,data = lamp)
        a<-summary(lamp.acv)
        pvalue[j] <- a[[1]]$`Pr(>F)`[1]
        post <- TukeyHSD(lamp.acv)
        result <- ""
        for (n in 1:nrow(post$A)) {
          if(post$A[n,4]<0.05){
            result <- paste(result,row.names(post$A)[n],sep = ";")
          }
        }
        post_hoc[j] <- ifelse(result==""|pvalue[j]>0.05,'NA',substring(result,2))
      }else{
        pvalue[j] <- 1
        post_hoc[j] <- 'NA'
      }
    }
    dif <- data.frame(new_protein[,c(1:fixlength)],LFQ_v,"ANOVA p value"=pvalue,"post-hoc"=post_hoc,stringsAsFactors = F,check.names = F)
    quant_pep <- intersect(which(apply(tmp, 1, function(x){sum(x==TRUE)}) == ncol(tmp)),which(pvalue<0.05))
    write.table(dif[quant_pep,1],paste0(difPath,"/diff_list.txt"),row.names=F,col.names=F,quote=F)
    
    cluster_path <- createdir(paste0(difPath, "/CLUSTER"))
    write.table(dif[quant_pep,c(1,(fixlength+1):(ncol(dif)-2))],file=paste0(cluster_path,"/1.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    cluster <- dif[quant_pep,(fixlength+1):(ncol(dif)-2)]
    cluster <- matrix(as.matrix(cluster),nrow=nrow(cluster),dimnames=list(dif[quant_pep,1],colnames(cluster))) 
    cluster <- t(scale(t(cluster),center = TRUE,scale = TRUE))
    cluster <- data.frame(ID=dif[quant_pep,1],cluster,stringsAsFactors = F,check.names = F)
    write.table(cluster,file=paste0(cluster_path,"/cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
    annot<-dif[quant_pep,c(1,ncol(dif)-1,ncol(dif))]
    write.table(annot,paste(difPath,"/1.txt",sep=""),sep='\t',row.names=F,col.names=T,quote=F)
    
    sheet_width <- c(rep(8.83, fixlength), rep(15, ncol(dif) - fixlength))
    sheetname<-gsub("\\|","_",as.character(oneway[i,1]),perl = TRUE)
    sheetname <- ifelse(nchar(sheetname)>31,substr(sheetname,1,31),sheetname)
    creatsheets(wb,sheetname,sheet_width,nrow(dif),ncol(dif))
    addStyle(wb,sheetname,createStyle(fgFill = "#575757"), rows = 1, cols = 1:fixlength, gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#4682B4"), rows = 1, cols = (fixlength + 1):(ncol(dif)-2), gridExpand = TRUE,stack=TRUE)
    addStyle(wb,sheetname,createStyle(fgFill = "#528B8B"), rows = 1, cols = (ncol(dif)-1):ncol(dif), gridExpand = TRUE,stack=TRUE)
    addStyle(wb, sheetname, createStyle(fontColour = "#FFFFFF"), rows = 1, cols = 1:ncol(dif), gridExpand = TRUE,stack=TRUE)
    writeData(wb,sheet=sheetname,dif,colNames=TRUE,rowNames=FALSE)
    
    record <- rbind(record,c(paste0(gsub("\\|","_",oneway[i,1]), "_oneway"), "-", "-", nrow(cluster)))
    
    creatsheets(wb1, sheetname, sheet_width, nrow(dif), ncol(dif))
    writeData(wb1, sheet=sheetname, dif, colNames=TRUE, rowNames=FALSE)
  }
}

saveWorkbook(wb, paste0(path_excel, "/附件3_蛋白质定量和差异分析列表.xlsx"), overwrite =TRUE)
saveWorkbook(wb1, "附件3_蛋白质定量和差异分析列表.xlsx", overwrite =TRUE)

#添加统计学参数
record <- rbind(record,c("",NA,NA,NA))
record <- rbind(record,c("统计学参数",NA,NA,NA))
record <- rbind(record,c("差异倍数",fc,NA,NA))
record <- rbind(record,c("附件1",length(unique(new_protein$Protein)),NA,NA))
wb <- createWorkbook() # 创建excel工作簿
addWorksheet(wb, "sheet1",gridLines = TRUE)
writeData(wb,sheet="sheet1",record,colNames=FALSE,rowNames=FALSE)
saveWorkbook(wb,"原始记录.xls",overwrite =TRUE)

#绘制差异蛋白展示图
if(nrow(diff_display)!=1){
  write.table(diff_display[-1,],file = paste0(path,"/Evaluation/diff_display.txt"),sep = "\t",row.names = FALSE, col.names =TRUE,quote=FALSE)
  data <- diff_display[-1,]
  rc <- function(x,y){
    a <- max(abs(x),abs(y))
    b <- min(abs(x),abs(y))
    if(a/100>1){
      m <- 100*ceiling(a/100)
      if(ceiling(abs(x)/100)%%4==0){
        n <- ceiling(b/(m/4))*(m/4)
        r <- c(m,n,4,m/4)
      }else{
        n <- ceiling(b/(m/5))*(m/5)
        r <- c(m,n,5,m/5)
      }
    }else{
      m <- 20*ceiling(a/20)
      n <- ceiling(b/20)*20
      r <- c(m,n,4,min(m,n))
    }
    if(abs(x)>=abs(y)){
      return(r)
    }else{
      return(c(r[2],r[1],r[3],r[4]))
    }
  }
  data$col <- factor(data$col, levels = c("xd","d","xu","u"))
  data$group <- factor(data$group)
  data[data$col=="xd"|data$col=="d",2] <- -data[data$col=="xd"|data$col=="d",2]
  up <- c()
  down <- c()
  for (i in 1:length(levels(data$group))) {
    up <- c(up, sum(data[(data$group==levels(data$group)[i])&(data$col=="xu"|data$col=="u"),2]))
    down <- c(down, sum(data[(data$group==levels(data$group)[i])&(data$col=="xd"|data$col=="d"),2]))
  }
  lim <- rc(min(down),max(up))
  b <- data$seqs
  b[b==0] <- NA
  mb <- seq(-lim[1],lim[2],by=lim[4])
  ling <- (2+lim[1]/(lim[1]+lim[2])*8)/15+0.005
  
  p <- ggplot(data, aes(x= group, y = seqs, fill = col)) +
    geom_bar(stat="identity",width = 0.4) + 
    scale_fill_manual(values = c("#1C86EE","#63B8FF","red","#F08080"))+   #c("#CD3333","#F08080","#458B00","#54FF9F")
    coord_flip() +
    theme(axis.title = element_blank(),
          axis.line.x.top = element_line(size = 0.1),
          axis.text.y = element_blank(),
          axis.line.y = element_blank(),
          axis.line.x.bottom = element_blank(),
          axis.ticks.y = element_blank(),
          axis.ticks.x.bottom = element_blank(),
          axis.text.x.bottom = element_blank(),
          panel.background = element_blank(),
          plot.margin = margin(2, 5, 2, 2, "cm"),
          legend.position = "none") + 
    geom_hline(aes(yintercept=0),colour="#CFCFCF") +
    scale_y_continuous(limits=c(-lim[1],lim[2]),expand = c(0,0),sec.axis = sec_axis(~.*1,breaks = mb,labels = abs(mb)))+
    geom_text(aes(label = abs(b)),size=1.5, position = position_stack(vjust = 0.5),na.rm = TRUE)
  gp <- ggdraw(p) + draw_label("Downregulated",x=ling-0.08,y=0.85,size = 8) + 
    draw_label("Upregulated",x=ling+0.07,y=0.85,size = 8) + 
    annotate("segment",x=ling,y=0.8,xend = ling,yend = 0.9,colour="#CFCFCF") +
    annotate("segment", x=0.8,y=0.25,xend = 0.8,yend = 0.72,colour="#CFCFCF")+
    draw_label("[n]",x=0.76,y=0.71)+
    draw_label("Comparasions",x=0.88,y=0.85,size = 8)+
    geom_rect(aes(xmin=ling-0.15,xmax=ling-0.15+0.015,ymin=0.15,ymax=0.18),fill="#1C86EE")+
    draw_label("FC<0.1",x=ling-0.15+0.05,y=0.17,size = 6)+
    geom_rect(aes(xmin=ling-0.15,xmax=ling-0.15+0.015,ymin=0.1,ymax=0.13),fill="#63B8FF")+
    draw_label(paste0("FC 0.1-", as.character(round(1/fc,3))),x=ling-0.15+0.06,y=0.12,size = 6)+
    geom_rect(aes(xmin=ling+0.1,xmax=ling+0.1+0.015,ymin=0.15,ymax=0.18),fill="red")+
    draw_label("FC>10",x=ling+0.1+0.05,y=0.17,size = 6)+
    geom_rect(aes(xmin=ling+0.1,xmax=ling+0.1+0.015,ymin=0.1,ymax=0.13),fill="#F08080")+
    draw_label(paste0("FC ", as.character(fc),"-10"),x=ling+0.1+0.05,y=0.12,size = 6)
  num <- 1
  for (aa in down) {
    gp <- gp + draw_label(abs(aa),x=0.08,y=(2.12+(num-0.4)/(length(down)+0.2)*3.24)/8,size = 10)
    num <- num +1
  }
  num <- 1
  for (aa in up) {
    gp <- gp + draw_label(abs(aa),x=0.76,y=(2.12+(num-0.4)/(length(up)+0.2)*3.24)/8,size = 10)
    num <- num +1
  }
  num <- 1
  for (aa in levels(data$group)) {
    gp <- gp + draw_label(aa,x=0.87,y=(2.12+(num-0.4)/(length(levels(data$group))+0.2)*3.24)/8,size = 6)
    num <- num +1
  }
  png(filename = paste0(path,"/Evaluation/dif_display.png"),width = 15,height = 8,units ="cm",bg="white",res=300)
  print(gp)
  dev.off()
  pdf(file = paste0(path,"/Evaluation/dif_display.pdf"),width = 5.95,height = 3.1733)
  print(gp)
  dev.off()
}











