#' @TODO 下载TCGA数据 - CNV数据
#' @param cancer_type TCGA project name, e.g. "TCGA-LIHC"
#' @param out_home TCGA数据根目录
#' @param files.per.chunk 一次下载包含的文件个数，越大越快（存疑，似乎并没有快到哪里去）
#' @returnType NULL
#' @return NULL
#'
#' @author ZGX
#
download_CNV_TCGA_hg38 <- function(cancer_type=NULL, out_home="~/Documents/Data/TCGA/", files.per.chunk=100){
    # http://www.bioconductor.org/packages/release/bioc/vignettes/TCGAbiolinks/inst/doc/download_prepare.html
    library(TCGAbiolinks)
    library(dplyr)
    library(DT)
    # 确保输出目录存在
    checkDir(paste0(out_home, cancer_type))
    # 设定输出文件路径
    out_Gene <- paste0(out_home, cancer_type, "/data_CNV_Gene.RData")
    out_Segment <- paste0(out_home, cancer_type, "/data_CNV_Segment.RData")
    # 下载Copy Number Variation数据 -- Gene Level Copy Number Scores
    if(!file.exists(out_Gene)){
        print(paste("Downloading CNV data (GISTIC2, Gene Level Copy Number Scores) for", cancer_type, "..."))
        query_tmp <- GDCquery(project=cancer_type, legacy=FALSE, data.category = "Copy Number Variation", data.type = "Gene Level Copy Number Scores")
        GDCdownload(query_tmp, method="api", files.per.chunk = files.per.chunk, directory=paste0(out_home, "GDCdata"))
        data_CNV_Gene <- GDCprepare(query=query_tmp, directory=paste0(out_home, "GDCdata"))
        save(data_CNV_Gene, file=out_Gene)

    }
    # 下载Copy Number Variation数据 -- Copy Number Segment
    if(!file.exists(out_Segment)){
        print(paste("Downloading CNV data (Copy Number Segment) for", cancer_type, "..."))
        query_tmp <- GDCquery(project=cancer_type, legacy=FALSE, data.category = "Copy Number Variation", data.type = "Copy Number Segment")
        GDCdownload(query=query_tmp, method = "api", files.per.chunk = files.per.chunk, directory=paste0(out_home, "GDCdata"))
        data_CNV_Segment <- GDCprepare(query=query_tmp, directory=paste0(out_home, "GDCdata"))
        save(data_CNV_Segment, file=out_Segment)
    }
    return(NULL)
}

