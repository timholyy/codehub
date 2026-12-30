#' @TODO 构建complexHeatmap函数需要的数据list
#' @param name 输入的数据名称，将会显示在对应的位置上
# 如果输入的是heatmap矩阵，则会显示在热图以及colorkey旁边
# 如果输入的是注释矩阵或向量，则会显示在legend中
#' @param inputArr 输入数据，可接受矩阵和向量
# 必须要注意的是，所有输入矩阵必须有列名和行名，而且注释矩阵的样本（行）顺序需要和热图矩阵一致
# 例如，绘制heatmap的数值型矩阵，要求行为样本，列为特征，并且必须给出行名和列名
# > head(heatmapArr)
#          Macrophage      CD8_T         NK CD8_T_Exhausted CD8_T_Effector
# 28483  -0.540464350 -0.4676794 -0.5472082     -0.41774769     -0.4296267
# 232179 -0.577386470 -0.3274977 -0.3009592     -0.66674185     -0.2578710
# 306904 -0.006722515  0.1817803  2.7543902      0.08024064      0.1764231
# 309619 -0.642905136  2.8457211 -0.2669633     -0.69569466      2.9861992
# 419250 -0.173415031  1.1140457 -0.5778045      2.74389916      0.8223773
# 448606  0.452089133 -0.5674835 -0.6350064      0.56230493     -0.6441134
# 例如，匹配的注释矩阵为
# > head(annoArr)
#        R_NR_type    Sex BestResponse Dead  MSI
# 28483         NR   Male           PD    1  MSS
# 232179         R   Male           PR    0 pMMR
# 306904        NR   Male           PD    0 PMMR
# 309619        NR Female           PD    0 pMMR
# 419250        NR   Male           PD    0 dMMR
# 448606        NR Female           PD    0 pMMR
#' @param heatmap_cols 热图颜色空间，例如c("blue", "white", "red")
#' @param anno_dis 是否是离散型注释数据
#' @param anno_cols_pal 注释颜色模板
#' @param annoType 只用于注释，决定注释是row还是column
#' @returnType list
#' @return 包含以下项目的列表 c("name", "arr", "annoType", "cols")，其中
# name将用作热图或注释以及对应legend的名称
# arr将用作数据
# annoType决定是row还是column注释
# cols决定图的颜色
# 例如，绘制列注释，PFS时间barplot的返回数据形如
# > anno_con_list
# $name
# [1] "PFS"
#
# $arr
#   [1]  63  68 175 253  22  63  57  35  63  84  72 168  76  69  31  83  63  62
#  [19]  50  62 249  55  53  66  62 167  60  63  84  62  62  83  64 236 832 100
#
# $annoType
# [1] "column"
#
# $cols
# [1] "grey80"
#'
#' @author ZGX
#' NOTE
getData_ComplexHeatmap <- function(name=NULL, inputArr=NULL, heatmap_cols=NULL, anno_dis=TRUE, anno_cols_pal=NULL, annoType=NULL, pch=NA){
  res_list <- list(name=name, arr=inputArr, annoType=annoType)
  # 数值型注释矩阵的颜色  -- stacked barplot
  if(!is.null(anno_cols_pal) && !anno_dis){
    cols <- getColor_palette(pal_name=anno_cols_pal, col_num=dim(inputArr)[2], pal_set="brewer", outfile=NULL, force=TRUE)
    names(cols) <- colnames(inputArr)
    res_list$cols <- cols
  }
  # 数值型向量的注释颜色  -- barplot
  if(is.null(anno_cols_pal) && !anno_dis){
    res_list$cols <- "grey80"
  }
  # 离散型注释矩阵的颜色
  if(!is.null(anno_cols_pal) && anno_dis){
    col_list <- list()
    for(i in 1:dim(inputArr)[2]){
      label_tmp <- sort(unique(as.character(inputArr[,i])))
      cols <- getColor_palette(pal_name=anno_cols_pal, col_num=length(label_tmp), pal_set="brewer", outfile=NULL, force=TRUE)
      names(cols) <- label_tmp
      na_idx <- which(is.na(names(cols)))
      if(length(na_idx)>0){
        names(cols)[na_idx] <- "NA"
      }
      col_list[[i]] <- cols
    }
    names(col_list) <- colnames(inputArr)
    res_list$cols <- col_list
  }
  # 热图颜色空间
  if(!is.null(heatmap_cols)){
    res_list$cols <- heatmap_cols
  }
  res_list$pch <- pch
  return(res_list)
}
