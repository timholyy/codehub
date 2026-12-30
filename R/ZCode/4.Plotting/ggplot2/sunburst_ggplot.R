#' @TODO 生成sunburst (ggsunburst)
#' @param inputArr 输入矩阵,ggplot格式
# > inputArr
#    tissue           node  size parent         colour
# 1  stroma           CD8+ 4.210                  CD8+
# 4  stroma    CD8+ & PD1+ 0.249   CD8+    CD8+ & PD1+
# 7  stroma    CD8+ & PD1- 3.961   CD8+    CD8+ & PD1-
# 10 stroma          CD68+ 0.792                 CD68+
#' @param outfile 输出文件路径，如果为NULL，则返回ggplot对象
#' @param outTmp 产生的中间文件路径
#' @param col_palette 使用的颜色模板
#' @param root_color 指定根节点的颜色，必须为有name的颜色向量，例如
#' @param stripe_col 是否使用条纹颜色
#' @param node_labels.min
#'
#' @author ZGX
#
sunburst_ggplot <- function(inputArr=NULL, outfile=NULL, outTmp="inputTmp.csv", col_palette="Set1", root_color=NULL, stripe_col=TRUE, node_labels.min=25, fontsize=11, fontsize_node=4, fontsize_leaf=2, width=7, height=7){
  # apt install r-cran-rpython
  # install.packages("http://genome.crg.es/~didac/ggsunburst/ggsunburst_0.0.10.tar.gz", repos=NULL, type="source")
  library(ggsunburst)
  library(grid)
  # 获取内环节点
  root_circle <- setdiff(as.character(inputArr[,"parent"]), as.character(inputArr[,"node"]))
  # 获取内环节点颜色
  if(is.null(root_color)){
    root_color <- getColor_palette(pal_name=col_palette, col_num=length(root_circle), pal_set="brewer", outfile=NULL, force=TRUE, print_info=FALSE)
    names(root_color) <- root_circle 
  }
  # 获取外环颜色list，其中颜色与内环节点的颜色同色系
  node_color_space_list <- list()
  for(group in names(root_color)){
    node_color_space_list[[group]] <- gradientColors(color_space=c("white", root_color[group]), resolution=4)[2:3]
  }
  # 获取外环节点
  node_list <- split(inputArr, f=inputArr[,"parent"])
  node_list <- lapply(node_list, function(x){as.character(x[,"node"])})
  # 匹配外环节点颜色
  node_color_list <- list()
  for(group in names(node_list)){
    col_tmp <- rep(node_color_space_list[[group]], length(node_list[[group]]))[1:length(node_list[[group]])]
    names(col_tmp) <- node_list[[group]]
    node_color_list[[group]] <- col_tmp
  }
  # 合并内环和外环颜色设置
  fill_manual_color <- c(Reduce("c", node_color_list), root_color)
  # 构建ggsunburst数据
  write.table(inputArr, file=outTmp, row.names=FALSE, sep=",")
  sb <- sunburst_data('inputTmp.csv', type = "node_parent", sep = ',', node_attributes = 'colour')
  # 添加内环节点的颜色映射
  sb_rects <- sb$rects
  sb_rects[,"colour"] <- as.character(sb_rects[,"name"])
  # root_color_idx <- match(names(root_color), as.character(sb_rects$name))
  # sb_rects[root_color_idx, "colour"] <- root_color
  sb$rects <- sb_rects
  # 绘图
  sunburst_obj <- sunburst(sb, rects.fill.aes="colour", node_labels=TRUE, rects.color=NA, node_labels.min=node_labels.min, node_labels.size=fontsize_node, leaf_labels.size=fontsize_leaf)
  # sb <- sunburst_data('inputTmp.csv', type = "node_parent", sep = ',')
  # sunburst(sb, rects.fill=fill_manual_color, node_labels=TRUE, rects.color =NA, node_labels.min=node_labels.min, node_labels.size=fontsize_node, leaf_labels.size=fontsize_leaf) + scale_fill_manual(breaks=names(fill_manual_color), values=fill_manual_color)
  # 是否使用条纹颜色
  if(stripe_col){
    sunburst_obj <- sunburst_obj + scale_fill_manual(breaks=names(fill_manual_color), values=fill_manual_color)
  }else{
    sunburst_obj <- sunburst_obj + scale_fill_brewer(palette=col_palette)
  }
  sunburst_obj <- sunburst_obj + theme_void(base_size=fontsize)
  if(!is.null(outfile)){
    checkDir(dirname(outfile))
    pdf(outfile, width=width, height=height)
    grid.draw(sunburst_obj)
    dev.off()
  }else{
    return(sunburst_obj)
  }
}