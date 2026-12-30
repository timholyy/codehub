#' @TODO 提取颜色函数
#' @param  pal_custom 自定义的颜色模板
#' @param  pal_name 模板名称，如果为NULL，则返回pal_custom中的第一组颜色
#' @param  pal_set 调用预设的模板R package
#' @param  col_num 需要的颜色数量
#' @param  outfile 输出颜色文件
#' @param  force 模板中颜色数量不足时，是否使用gradientColors函数，强行生成足够多的颜色
#' @returnType character
#' @return 如果上面三个参数都为空，则返回包含七个颜色的自定义颜色组
#'
#' @author ZGX
# from http://colorbrewer2.org
getColor_palette <- function(pal_custom=c("custom_7", "hallmarks_6", "hallmarks_10", "jimmy", "yye1", "yye2"), pal_name="Set1", col_num=NULL, pal_set=c("brewer", "wesanderson", "ggsci"), outfile=NULL, force=TRUE, print_info=FALSE){
  library(scales)
  library(RColorBrewer)
  library(wesanderson)
  library(ggsci)
  # 
  if(print_info){
    
    # 使用RColorBrewer模板
    print("Availible color palette in R package RColorBrewer:")
    print(brewer.pal.info)
  }else{
    resCols <- c()
    if(!is.null(pal_name)){
      if(pal_set[1]=="brewer"){
        
        # 使用RColorBrewer模板
        print("Availible color palette in R package RColorBrewer:")
        # print(brewer.pal.info)
        resCols <- brewer.pal(n=col_num, name=pal_name)
      }
      if(pal_set[1]=="wesanderson"){
        
        print("Availible color palette in R package wesanderson:")
        # print(brewer.pal.info)
        resCols <- wes_palette(pal_name, n=col_num, type="continuous")
        # FantasticFox7 <- c("#DD8D29", "#E0BB0D", "#AEC542", "#46ACC8", "#B09243", "#D45E0B", "#B40F20")
        # Darjeeling7 <- c("#FF0000", "#556A5B", "#50A45C", "#F2AD00", "#F69100", "#C49647", "#5BBCD6")
        # Darjeeling8 <- c("#FF0000", "#6D5B4E", "#22A176", "#ACA927", "#F3A100", "#F88900", "#B59C5B", "#5BBCD6")
      }
      if(pal_set[1]=="ggsci"){
        print("Availible color palette in R package wesanderson:")
        # show_col(pal_nejm("default")(8))
        # print(brewer.pal.info)
        # resCols <- wes_palette(pal_name, n=col_num, type="continuous")
      }
    }else{
      # 使用自定义的颜色模板
      if(pal_custom[1]=="custom_7")
        resCols <- c("#CB2627", "#176BA1", "#E69091", "#DF782C", "#40974A", "#9EC5D8", "#58347E")
      if(pal_custom[1]=="hallmarks_6")
        resCols <- c("#009E58", "#744300", "#231F20", "#007EB1", "#EE3C32", "#839098")
      if(pal_custom[1]=="hallmarks_10")
        resCols <- c("#7F3E98", "#009E58", "#744300", "#D12890", "#007EB1", "#DF7A1C", "#231F20", "#EE3C32", "#123897", "#839098")
      if(pal_custom[1]=="jimmy"){
        resCols <- c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",
          "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
          "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
          "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")
      }
      if(pal_custom[1]=="yye1"){
        # 初始化颜色设置  -- 提取于叶幼琼老师代码，对应".cluster_cols"
        resCols <- c("#DC050C", "#FB8072", "#1965B0", "#7BAFDE", "#882E72",
          "#B17BA6", "#FF7F00", "#FDB462", "#E7298A", "#E78AC3",
          "#33A02C", "#B2DF8A", "#55A1B1", "#8DD3C7", "#A6761D",
          "#E6AB02", "#7570B3", "#BEAED4", "#666666", "#999999",
          "#aa8282", "#d4b7b7", "#8600bf", "#ba5ce3", "#808000",
          "#aeae5c", "#1e90ff", "#00bfff", "#56ff0d", "#ffff00")
      }
      if(pal_custom[1]=="yye2"){
        # 初始化颜色设置  -- 提取于叶幼琼老师代码，对应".cluster_cols2"
        resCols <- c("#82B446", "#4682b4", "#ff6633", "#3333FF", "#cc66cc", "#CC3399",
          "#E69F00", "#660099", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7",
          "#E6AB02", "#7570B3", "#666666", "#ba5ce3", "#E6AB02",  "#aeae5c", "#BEAED4", 
          "#0066cc","#E78AC3", "#A6761D", "#E69F00", "#56B4E9", "#009E73", "#F0E442") 
      }
      resCols <- resCols[1:col_num]
    }
    # 是否强行产生足够多的颜色
    if(force){
      if(length(resCols)<col_num)
        resCols <- gradientColors(resCols, resolution=col_num)
    }
    # 是否显示颜色
    if(!is.null(outfile)){
      pdf(outfile, width=col_num*3)
      barplot(as.matrix(rep(1, length(resCols))), names.arg=resCols, col=resCols, beside=TRUE)
      dev.off()
    }
    return(resCols)
  }
}
