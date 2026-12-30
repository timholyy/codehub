#' @TODO 下载TCGA数据 - SNV数据
#' @param cancer_type TCGA project name, e.g. "TCGA-LIHC"
#' @param out_home TCGA数据根目录
#' @param files.per.chunk 一次下载包含的文件个数，越大越快（存疑，似乎并没有快到哪里去）
#' @param mut_pipeline 下载哪一种mutation calling method的结果
#' @returnType NULL
#' @return NULL
#'
#' @author ZGX
#
download_SNV_TCGA_hg38 <- function(cancer_type=NULL, out_home="~/Documents/Data/TCGA/", mut_pipeline="mutect2", files.per.chunk=100){
    # pipelines: Four separate variant calling pipelines are implemented for GDC data harmonization. 
    # Options: "mutect2", "muse", "varscan2", "somaticsniper"
    # For more information: https://gdc-docs.nci.nih.gov/Data/Bioinformatics_Pipelines/DNA_Seq_Variant_Calling_Pipeline/
    # http://www.bioconductor.org/packages/release/bioc/vignettes/TCGAbiolinks/inst/doc/mutation.html
    library(TCGAbiolinks)
    library(dplyr)
    library(DT)
    # 确保输出目录存在
    checkDir(paste0(out_home, cancer_type))
    # 设定输出文件路径
    out_SNV <- paste0(out_home, cancer_type, "/data_SNV.RData")
    if(!file.exists(out_SNV)){
        print(paste("Downloading SNV data in MAF format for", cancer_type, "..."))
        cancer_type2 <- gsub("TCGA-", "", cancer_type)
        data_SNV <- GDCquery_Maf(tumor=cancer_type2, save.csv = FALSE, directory=paste0(out_home, "GDCdata"), pipelines = mut_pipeline)
        data_SNV <- as.data.frame(data_SNV, check.names=FALSE)
        save(data_SNV, file=out_SNV)
    }
    # plotmafSummary(maf = data_SNV, rmOutlier = TRUE, addStat = 'median', dashboard = TRUE)
    return(NULL)
}
