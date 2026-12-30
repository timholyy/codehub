#' @TODO GEO数据简单处理(GEO平台的soft文件)
#' @title ### GEO数据集简单处理v2
#' @description 只进行探针对应和clinical提取，不进行过滤和log处理（相比于第一版，处理规则2有变动，之前是只取第一个，现在是去掉）
#' 处理标准如下：
#' 1.去掉空载探针
#' 2.一个探针对应多个symbol则去掉
#' 3.多个探针对应同一个symbol则中值处理
#' @param dataset GSE编号
#' @param soft GPL编号
#' @param id GEO文件路径，默认为当前路径；如果路径下已有文件，则直接读取否则程序自动联网下载（比较慢）
#' @param fun 多个探针对应一个基因，取值方式；字符串，重复向量的处理方式，默认median，可以是mean/max等等
#' @param getGPL 是否需要下载soft文件，默认不下载
#' @return *list*
#' @examples GEO_datapro_v2(dataset = "GSE54691", soft = "GPL8737", id = "/Pub/Users/cuiye/database/idata/CY0032_GSE54691_GPL8737/data/")
#' @author *CY*
#'
GEO_datapro_v2 <- function(dataset = NULL, soft = NULL, id = getwd(), fun = "median", getGPL = FALSE) {
    library(tidyverse)
    if (!dir.exists(id)) {
        dir.create(id, recursive = TRUE)
    }
    Sys.setenv("VROOM_CONNECTION_SIZE" = 10000000)
    options("download.file.method.GEOquery" = "libcurl")
    library(GEOquery)
    gse <- getGEO(GEO = dataset, destdir = id, GSEMatrix = TRUE, getGPL = getGPL)
    if (length(gse) < 2) {
        setname <- paste0(dataset, "_series_matrix.txt.gz")
    } else {
        setname <- paste0(dataset, "-", soft, "_series_matrix.txt.gz")
    }
    data_exprs <- exprs(gse[[setname]])
    data_clinical <- pData(gse[[setname]])
    probe <- getGEO(filename = paste0(id, "./", soft, ".soft"))
    # 探针ID和Symbol对应关系提取以及过滤保留
    if(sum(grepl("Symbol", colnames(probe@dataTable@table), ignore.case = TRUE)) > 0){
        probe2symbol <- probe@dataTable@table[, c(1, which(grepl("Symbol", colnames(probe@dataTable@table), ignore.case = TRUE))[1])] %>% 
                    dplyr::rename(id = 1, gene_name = 2) %>% 
                    filter(nchar(`gene_name`) > 0, !grepl(pattern = "///", x = `gene_name`))
    }else if (sum(grepl("gene_assignment", colnames(probe@dataTable@table), ignore.case = TRUE)) > 0) {
        probe2symbol <- probe@dataTable@table[, c(1, which(grepl("gene_assignment", colnames(probe@dataTable@table), ignore.case = TRUE))[1])] %>% 
                    dplyr::rename(id = 1, gene_name = 2) %>% 
                    filter(nchar(`gene_name`) > 0, !grepl(pattern = "//", x = `gene_name`))
    }else if (sum(grepl("ORF", colnames(probe@dataTable@table), ignore.case = TRUE)) > 0) {
        probe2symbol <- probe@dataTable@table[, c(1, which(grepl("ORF", colnames(probe@dataTable@table), ignore.case = TRUE))[1])] %>% 
                    dplyr::rename(id = 1, gene_name = 2) %>% 
                    filter(nchar(`gene_name`) > 0, !grepl(pattern = ",", x = `gene_name`))
    }else if (sum(grepl("GB_ACC", colnames(probe@dataTable@table), ignore.case = TRUE)) > 0) {
        probe2symbol <- probe@dataTable@table[, c(1, which(grepl("GB_ACC", colnames(probe@dataTable@table), ignore.case = TRUE))[1])] %>% 
                    dplyr::rename(id = 1, gene_name = 2) %>% 
                    filter(nchar(`gene_name`) > 0, !grepl(pattern = ",", x = `gene_name`))
    }
    probe2symbol <- probe2symbol %>% filter(`gene_name` != "---", `gene_name` != "NA")
    # 表达谱
    data_exprs <- exp_martix_id_convert_extract(input = data_exprs, gene_map = probe2symbol, type = NULL, fun = fun)
    # 返回结果
    return(list(data_exprs = data_exprs, data_clinical = data_clinical))
}
