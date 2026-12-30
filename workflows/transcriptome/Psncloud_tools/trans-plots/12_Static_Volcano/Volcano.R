#!/usr/bin/env Rscript
argv=commandArgs(T)
suppressMessages(library(ggplot2))
suppressMessages(library(ggrepel))
suppressMessages(library(tidyverse))
library(showtext)

#theme(text=element_text("serif"))

#导入字体
AddFont <- function(font_path){
  font_add("Arial", paste(font_path,"arial.ttf",sep="/"))
  font_add("Times New Roman", paste(font_path,"times.ttf",sep="/"))
  font_add("Calibri", paste(font_path,"calibri.ttf",sep="/"))
  font_add("verdana", paste(font_path,"verdana.ttf",sep="/"))
  font_add("宋体", paste(font_path,"simsun.ttc",sep="/"))
  font_add("仿宋", paste(font_path,"simfang.ttf",sep="/"))
  font_add("楷体", paste(font_path,"simkai.ttf",sep="/"))
  font_add("黑体", paste(font_path,"simhei.ttf",sep="/"))
}

#font_families()


##################################################
#createDir

createDir <- function(dir){
  if(!dir.exists(dir)){
    dir.create(dir)
  }
}


##################################################
#plot
plot_Volcano <- function(infile,FontPath,up_color,down_color,nodiff_color,dotsize,FC,sigLevel,ylimit,genelist,listfont,listsize,listcolor,title,titlefont,titlesize,titlecolor,xtitle,xtitlefont,xtitlesize,xtitlecolor,xtextfont,xtextsize,xtextcolor,ytitle,ytitlefont,ytitlesize,ytitlecolor,ytextfont,ytextsize,ytextcolor,legendtextfont,legendtextsize,legendtextcolor,width,height,outdir){
  #导入字体
  AddFont(FontPath)
  #自动调用showtext,否则无法在ggsave()中使用,因为ggsave会自动打开和关闭图形设备
  showtext_auto(enable=TRUE)
  #读入文件
  df <- read.table(infile, sep = "\t", header = TRUE, stringsAsFactors = F, check.names = F, quote = "")
  df <- na.omit(df)
  colnames(df)[1] <- "id"
  colnames(df)[2] <- "log2FoldChange"
  df$logp_q <- -log10(df[,3])
  
  
  #根据差异倍数和显著性阈值确定基因上下调
  lfc <- log2(FC)
  df$Regulation[df[,2] > lfc & df[,3] <= sigLevel] <- "Up"
  df$Regulation[df[,2] < -1*lfc & df[,3] <= sigLevel] <- "Down"
  df$Regulation[abs(df[,2]) <= lfc | df[,3] > sigLevel] <- "NoDiff"
  
  #表达上调、下调、无差异的基因的数目
  up_count <- dim(df[df$Regulation=="Up",])[1]
  down_count <- dim(df[df$Regulation=="Down",])[1]
  nodiff_count <- dim(df[df$Regulation=="NoDiff",])[1]
  
  #图例
  up_legend_text <- paste("Up (",up_count,")",sep="")
  down_legend_text <- paste("Down (",down_count,")",sep="")
  nodiff_legend_text <- paste("NoDiff (",nodiff_count,")",sep="")
  legend_text <- c(up_legend_text,down_legend_text,nodiff_legend_text)
  
  #点的颜色
  dotcolor <- c(up_color,down_color,nodiff_color)
  
  #数据截取
  if(ylimit != "None"){
    ymax <- max(df$logp_q)
    if(ylimit < ymax) {
      df <- df[df$logp_q <= ylimit,]
    }
  }
  
  #dim(df)
  
  #绘图
  if (title=="None"){
    title=""
  }
  
  p <- ggplot(df, aes(log2FoldChange, logp_q, color = Regulation)) + 
    geom_point(alpha=0.7,size=dotsize) + 
    scale_color_manual(values=dotcolor,    #修改图例标签的颜色，顺序，内容
                       limits=c("Up", "Down", "NoDiff"),
                       labels=legend_text) +    
    labs(x=xtitle,y=ytitle,title=title) +
    #添加辅助线
    geom_vline(xintercept = lfc, alpha = .9,color="black",linetype="dashed", size = 0.25) +    
    geom_vline(xintercept = -1*lfc, alpha = .9,color="black",linetype="dashed", size = 0.25) + 
    geom_hline(yintercept = -log10(sigLevel), color="black",alpha = .9,linetype="dashed", size = 0.25) +
    #theme_bw() +
    theme(panel.background = element_blank(),
          panel.border = element_rect(fill = "transparent",color='black'),
          plot.title = element_text(family = titlefont, size = titlesize, color = titlecolor, face = "bold", hjust = 0.5),
          axis.title.x = element_text(family = xtitlefont, size = xtitlesize, color = xtitlecolor),
          axis.text.x = element_text(family = xtextfont, size = xtextsize, color = xtextcolor),
          axis.title.y = element_text(family = ytitlefont, size = ytitlesize, color = ytitlecolor),
          axis.text.y = element_text(family = ytextfont, size = ytextsize, color = ytextcolor),
          legend.title = element_blank(),
          legend.text = element_text(family = legendtextfont, size = legendtextsize, color = legendtextcolor)
          )
    
    
  
  #y轴截取
  if(ylimit != "None"){
    p <- p + ylim(c(0,ylimit)) 
  }
  
  #添加基因标注
  listsize=listsize*(5/14)
  if(genelist != "None"){
    genes <- unlist(strsplit(as.character(genelist),","))
    if(listcolor == "default"){
      p <- p + geom_text_repel(data=df %>% filter(id %in% genes),
                               aes(label=id),
                               show.legend = FALSE,
                               box.padding=unit(0.5, "lines"), 
                               point.padding=NA,
                               segment.colour = "black",
                               min.segment.length=0.01,
                               family=listfont,
                               size=listsize)
    }else{
      p <- p + geom_text_repel(data=df %>% filter(id %in% genes),
                               aes(label=id),
                               show.legend = FALSE,
                               box.padding=unit(0.5, "lines"), 
                               point.padding=NA,
                               segment.colour = "black",
                               min.segment.length=0.01,
                               family=listfont,
                               size=listsize,
                               color=listcolor)      
    }
  }
  
  #输出图片
  #p
  createDir(outdir)
  ggsave(paste(outdir,"Volcano.pdf",sep="/"),width=width,height = height)
  ggsave(paste(outdir,"Volcano.png",sep="/"),width=width,height = height)
  
}


#main
main=function(conf){
  if(conf != ""){
    source(conf)
  }
  
  plot_Volcano(infile,FontPath,up_color,down_color,nodiff_color,dotsize,FC,sigLevel,ylimit,genelist,listfont,listsize,listcolor,title,titlefont,titlesize,titlecolor,xtitle,xtitlefont,xtitlesize,xtitlecolor,xtextfont,xtextsize,xtextcolor,ytitle,ytitlefont,ytitlesize,ytitlecolor,ytextfont,ytextsize,ytextcolor,legendtextfont,legendtextsize,legendtextcolor,width,height,outdir)


}  

main(argv[1])





