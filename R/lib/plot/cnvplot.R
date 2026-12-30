#' @TODO 根据GISTIC2在线分析结果，绘制突变在染色体上的分布情况
#' @param id 输入路径
#' @param od 输出路径
#' @author *CY*
#'
cnvplot <- function(id = NULL, od = NULL) {
    library(maftools)
    library(tidyverse)
    if (!dir.exists(od)) {
        dir.create(od, recursive = TRUE)
    }
    all.lesions <- str_glue("{id}/all_lesions.conf_90.txt")
    amp.genes <- str_glue("{id}/amp.genes.conf_90.txt")
    del.genes <- str_glue("{id}/del.genes.conf_90.txt")
    scores.gis <- str_glue("{id}/scores.gistic")
    laml.gistic <- readGistic(
        gisticAllLesionsFile = all.lesions, gisticAmpGenesFile = amp.genes,
        gisticDelGenesFile = del.genes, gisticScoresFile = scores.gis, isTCGA = TRUE
    )
    pdf(file = str_glue("{od}/Figure_cnv.pdf"), width = 10, height = 3)
    gisticChromPlot(gistic = laml.gistic)
    dev.off()
}
