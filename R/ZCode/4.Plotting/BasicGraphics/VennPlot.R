#' @TODO 韦恩图（Venn）
#
# inputList, 输入的列表，要求具有名字
# fileName, 输出文件
# inputCols, 设定颜色
#
# FantasticFox7 <- c("#DD8D29", "#E0BB0D", "#AEC542", "#46ACC8", "#B09243", "#D45E0B", "#B40F20")
VennPlot <- function(inputList=NULL, fileName=NULL, inputCols=getColor_palette(col_num=length(sig_diff_gene_list2)), hyper.test=FALSE, total.population=NULL){
  library(VennDiagram)
  # 不输出韦恩图的log文件
  # Like Ed Hagen already mentioned, VennDiagram is making usage of the futile.logger package. You can suppress logging messages below ERROR severity, by setting the threshold to the corresponding logger. In your case:
  library(futile.logger)
  flog.threshold(ERROR, name = "VennDiagramLogger")
  # venn.diagram(...)
  # should do the trick.

  # 生成venn图对象
  venn.plot <- venn.diagram(inputList, filename=NULL, col="transparent", fill=inputCols, cex=1.5, fontface="bold", cat.cex=1.5, cat.dist=0.07, hyper.test=hyper.test, total.population=total.population)

  # 输出韦恩图
  if(!is.null(fileName)){
    pdf(fileName)
    grid.draw(venn.plot)
    dev.off()
  }
  return(venn.plot)
}

#输入上面返回的list
# VennBarplot <- function(inputList, fileName){
#   library(VennDiagram)
#   plotInput <- list()
#   for(i in 1:length(inputList)){
#     plotInput[[i]] <- unique(apply(inputList[[i]][,1:3], 1, paste, collapse=","))
#   }
#   names(plotInput) <- names(inputList)

#   pdf(paste(fileName))
#   # 画韦恩图
#   venn.plot <- venn.diagram(plotInput[1:4], filename = NULL, col = "transparent", fill = c("cornflowerblue", "green", "yellow", "darkorchid1"), cex = 1.5, fontface = "bold", cat.cex = 1.5, cat.dist = 0.07)
#   grid.draw(venn.plot)
#   # 画柱状图
#   tt1 <- data.frame(Elements=names(plotInput), Num=sapply(1:length(plotInput), function(x){length(plotInput[[x]])}))
#   perc <- paste(round((tt1$Num)/sum(tt1$Num), 2)*100, "%)", sep="")
#   tt1barplot <- barplot(tt1$Num, col="steelblue", names.arg=tt1$Elements, space=0.5, font.lab=2, border="white", horiz=TRUE,las=2)
#   text(cex=0.8, x=tt1barplot, y=tt1$Num+10, lab=paste(tt1$Num, perc, sep=" ("))#在每一个柱上显示柱子的数目和占总数的百分比
#   box(bty="l")
#   dev.off()
# }
