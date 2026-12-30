#' @TODO 排版ggsurvplots对象，并输出
#' @param ggsurvplot_list ggsurvplot对象list
#' @param outfile 输出文件路径
#' @returnType NULL
#' @return NULL
#' @author ZGX
#
arrange_surv_plots <- function(ggsurvplot_list=NULL, outfile=NULL, ncol = 2, nrow = 2, width=7, height=7){
  library(survminer)
  surv_plot_res <- arrange_ggsurvplots(x=ggsurvplot_list, print = FALSE, ncol = ncol, nrow = nrow)
  checkDir(dirname(outfile))
  ggsave(filename=outfile, plot=surv_plot_res, width=width, height=height, device="pdf")
}