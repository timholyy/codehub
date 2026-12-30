#' @TODO 基于Monocle2输出轨迹推断图
#' @param monocle_ordered_obj 经过Monocle2计算之后的CDS对象
#' @param outfile_prefix 输出文件路径前缀
#' @param color_by 基于哪一列特征将图像中的点标记颜色
#' @param color_manual 设定的颜色映射，具有name的字符型向量。name为特征，value为颜色
#' @param split_by 是否基于特定特征将图像分割展示，该特征对应于meta.data中的列
#' @param nrow 如果split_by非空，那么分割之后的图像，分为几行展示
#' @param marker_genes 输出哪些基因的动态表达
#' @param nrow_marker 基因表达动态分为几行展示
#' @param ncol_marker 基因表达动态分为几列展示
#' @param width_traj 细胞轨迹的宽
#' @param height_traj 细胞轨迹的高
#
#' @returnType 
#' @return 
#
#' @author ZGX
#
trajectory_monocle2_plot <- function(monocle_ordered_obj=NULL, outfile_prefix=NULL, 
  color_by="Pseudotime", color_manual=NULL, split_by=NULL, nrow=2, 
  marker_genes=NULL, nrow_marker=1, ncol_marker=NULL, 
  width_traj=7, height_traj=7){
  library(monocle)
  # 设定输出文件路径
  outfile_trajectory <- paste0(outfile_prefix, ".monocle2_trajectory.", color_by, ".pdf")
  # 构建轨迹ggplot对象
  ggobj_trajectory <- plot_cell_trajectory(cds=monocle_ordered_obj, color_by=color_by, cell_size=1, theta=(-10), show_branch_points=TRUE, show_tree=TRUE)
  # 设定颜色
  # if(is.null(color_manual)){
  #   ggobj_trajectory <- ggobj_trajectory + scale_color_viridis_c()
  # }else{
  #   ggobj_trajectory <- ggobj_trajectory + scale_color_manual(breaks=names(color_manual), values=color_manual, name="")
  # }
  # 分割显示
  if(!is.null(split_by)){
    print(paste("split graph by", split_by))
    exprs_str <- paste0("ggobj_trajectory <- ggobj_trajectory + facet_wrap(~", split_by, ", nrow=", nrow, ")")
    eval(parse(text=exprs_str))
  }
  # ggobj_trajectory <- ggobj_trajectory + theme(legend.position="right", legend.title = element_blank())
  ggsave(filename=outfile_trajectory, plot = ggobj_trajectory, width = width_traj, height = height_traj)
  # 输出marker基因的时序表达
  if(!is.null(marker_genes)){
    # 设定输出路径
    outfile_genes_pseudotime <- paste0(outfile_prefix, ".genes_pseudotime.", color_by, ".pdf")
    # 基于输入的marker genes提取数据
    com_genes <- intersect(rownames(monocle_cds_rd_ordered), marker_genes)
    cds_subset <- monocle_ordered_obj[com_genes, ]
    # 构建基因表达时序ggplot对象
    height_tmp <- 3*nrow_marker
    width_tmp <- 3*ncol_marker
    ggobj_genes_pseudotime <- plot_genes_in_pseudotime(cds_subset, color_by = color_by, nrow = NULL, ncol = 1)
    ggsave(filename=outfile_genes_pseudotime, plot = ggobj_genes_pseudotime, width = width_tmp, height = height_tmp)
  }
}
