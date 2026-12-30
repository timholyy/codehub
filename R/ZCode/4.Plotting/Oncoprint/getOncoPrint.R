#' @TODO 突变landscape (ComplexHeatmap::oncoPrint)
#' @param inputData_OncoPrint 输入矩阵，来自getData_OncoPrint()
#‘ 若某个基因在某个样本中有多种变异，则以;分隔
# > head(mutArr_df[,1:10])
#                           P-0024731-T01-IM6 P-0025115-T01-IM6 P-0015649-T01-IM6
# PIK3CB                    Missense_Mutation              <NA>              <NA>
# TP53                      Missense_Mutation Nonsense_Mutation Missense_Mutation
# PIK3C2G Missense_Mutation;Nonsense_Mutation              <NA>              <NA>
# AXIN1                     Missense_Mutation              <NA> Missense_Mutation
# RECQL4                         In_Frame_Del              <NA>              <NA>
# GLI1                        Frame_Shift_Del              <NA>              <NA>
#
#' @param mutType 突变类型，字符型向量，例如
# > mutType
#  [1] "Missense"                     "CdsStopSNV"                  
#  [3] "MultiAAMissense"              "InFrameDeletion"             
#  [5] "Nonsense"                     "Frameshift"              
#' @param row_split 基于字符型向量进行行分割，该向量长度与矩阵行数相等
#' @param column_split 基于字符型向量进行列分割，该向量长度与矩阵列数相等
#' @param cBioPortal_Style 是否使用cBioPortal样式，如果TRUE，则要求输入矩阵的mutType只能有如下三种
# HOMDEL, big blue, 删失
# AMP, big red, 扩增
# MUT, small green, 突变
#' @param outfile 输出文件路径
#' @param width 输出文件宽度，单位inches
#' @param height 输出文件高度，单位inches
#' @returnType 
#' @return 
#
#' @author ZGX
#
getOncoPrint <- function(inputData_OncoPrint=NULL, mutType=NULL, row_split=NULL, top_annotation=NULL, right_annotation=NULL, column_split=NULL, show_column_names=FALSE, cBioPortal_Style=FALSE, outfile=NULL, col_pal_name="Paired", width=7, height=7){
  library(ComplexHeatmap)
  # ======================================================================================================================
  # OncoPrint热图配置
  # ======================================================================================================================
  # 突变类型的颜色
  mutType_cols <- c()
  if(!is.null(mutType)){
    mutType_cols <- getColor_palette(pal_name=col_pal_name, col_num=length(mutType), pal_set="brewer", outfile=NULL, force=TRUE, print_info=FALSE)
    names(mutType_cols) <- mutType
  }
  # if(sum(is.na(names(mutType_cols)))==2){
  #   mutType_cols <- mutType_cols[1:2]
  # }
  
  # 突变的显示模式
  # For the self-defined graphic function (the functions in alter_fun, there should be four arguments 
  # which are positions of the grids on the oncoPrint (x and y), 
  # and widths and heights of the grids (w and h, which is measured in npc unit). 
  # Proper values for the four arguments are sent to these functions automatically from oncoPrint().
  # now alter_fun should accept a fifth argument which is a logical vector. This logical vector shows 
  # whether different alterations exist for current gene in current sample.
  # Let’s assume in a grid there is only snv event, then v for this grid is:
  ##   snv indel 
  ##  TRUE FALSE
  alter_fun_my = function(x, y, w, h, v) {
    n = sum(v)
    w = w * 0.95
    h = h * 0.9
    grid.rect(x, y, w*0.95, h*0.9, gp = gpar(fill="white", col=NA))
    # grid.rect(x, y, w*0.95, h*0.9, gp = gpar(fill="#CCCCCC", col=NA))
    if(n){
      grid.rect(x, y - h*0.5 + 1:n/n*h, w*0.9, 1/n*h,gp = gpar(fill = mutType_cols[names(which(v))], col = NA), just = "top")
    }
  }
  # 是否使用cBioPortal样式
  if(cBioPortal_Style){
    print("Using cBioPortal Style ...")
    mutType_cols = c("HOMDEL" = "blue", "AMP" = "red", "MUT" = "#008000")
    alter_fun_my = list(
      background = function(x, y, w, h) {
        grid.rect(x, y, w-unit(0.5, "mm"), h-unit(0.5, "mm"), 
        gp = gpar(fill = "#CCCCCC", col = NA))
      },
      # big blue
      HOMDEL = function(x, y, w, h) {
        grid.rect(x, y, w-unit(0.5, "mm"), h-unit(0.5, "mm"), 
        gp = gpar(fill = mutType_cols["HOMDEL"], col = NA))
      },
      # big red
      AMP = function(x, y, w, h) {
        grid.rect(x, y, w-unit(0.5, "mm"), h-unit(0.5, "mm"), 
        gp = gpar(fill = mutType_cols["AMP"], col = NA))
      },
      # small green
      MUT = function(x, y, w, h) {
        grid.rect(x, y, w-unit(0.5, "mm"), h*0.33, 
        gp = gpar(fill = mutType_cols["MUT"], col = NA))
      }
    )
  }
  # ======================================================================================================================
  # OncoPrint热图主体
  # ======================================================================================================================
  heatmap_mut <- oncoPrint(inputData_OncoPrint, get_type=function(x){strsplit(x, ";")[[1]]}, alter_fun = alter_fun_my, col=mutType_cols, 
    top_annotation=top_annotation, bottom_annotation=NULL,
    show_column_names=show_column_names, column_order=NULL, row_split=row_split, column_split=column_split,
    column_title = "Mutation Landscape", heatmap_legend_param=list(title = "Mutation type", bottom_annotation_height=1),
    remove_empty_columns=FALSE)
  # 输出文件
  checkDir(dirname(outfile))
  pdf(outfile, width=width, height=height)
  draw(heatmap_mut)
  dev.off()
}




