#' @TODO 基于R包cgdsr从cbioportal上下载TCGA数据库的临床信息
#' @title ### 基于R包cgdsr从cbioportal上下载TCGA数据库的临床信息
#' @param cancer 字符串向量，癌症简写小写，比如cesc，默认NULL
#' @return *data.frame*
#' @examples data_clinical <- download_clinical_by_cgdsr("ov")
#' @author *CY*
#'
download_clinical_by_cgdsr <- function(cancer = NULL) {
    # BiocManager::install("cgdsr")
    library(cgdsr)
    mycgds <- CGDS("http://www.cbioportal.org/")
    caselist <- getCaseLists(mycgds, paste0(cancer, "_tcga"))[, 1]
    if (!is.null(caselist)) {
        message("exists Case is \n", str_c(caselist, "\n"))
        message(str_glue("download {cancer}_tcga_all"))
        clinical <- getClinicalData(mycgds, str_glue("{cancer}_tcga_all"))
        return(clinical)
    } else {
        message(str_glue("{cancer} is not in packages cgdsr"))
        return(data.frame())
    }
}

