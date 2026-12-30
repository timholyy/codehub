#' @TODO 根据getSubpopulation得到的结果进行UMAP降维可视化
#' @param subpopulation.info getSubpopulation得到的克隆亚群信息。
#' @param fit_ellipse 是否绘制拟合的椭圆。
#' @param color 点的类别颜色。
#' @returnType ggplot object
#' @return umap散点图。
#'
#' @author JZD
umap.plot <- function(subpopulation.info = NULL, fit_ellipse = T, color = c("#3EA9DF", "#9180BA", "#EF4822", "#7BC143", "#FBBC05", "#808080")){
  library(umap)
  library(ggplot2)
  seg.matrix.umap <- as.data.frame(umap(subpopulation.info$seg.matrix)$layout)
  colnames(seg.matrix.umap) <- c("UMAP1", "UMAP2")
  seg.matrix.umap$cluster <- as.factor(subpopulation.info$cluster)
  seg.umap.plot <- ggplot(seg.matrix.umap, aes(x = UMAP1, y = UMAP2, color = cluster))
  if(fit_ellipse){
    seg.umap.plot <- seg.umap.plot + stat_ellipse(geom = "polygon", alpha = 0.15)
  }
  seg.umap.plot <- seg.umap.plot +
    geom_point(size = 2.5) +
    scale_color_manual(values=color[1:length(unique(subpopulation.info$cluster))]) +
    theme_bw() +
    theme(panel.grid = element_blank())
  return(seg.umap.plot)
}
