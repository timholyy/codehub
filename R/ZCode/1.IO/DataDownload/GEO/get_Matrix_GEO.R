
#' @TODO 基于GSE ID获取对应的"series matrix"数据和表型数据
#' @param  GSE_ID 输入GSE ID，例如"GSE16879"
#' @param  method 下载方法
#' @returnType list
#' @return
#'
# > head(data_matrix[,1:5])
#           GSM364627 GSM364628 GSM364629 GSM364630 GSM364631
# 1007_s_at    1466.2    1417.8    1283.4    1801.8    1600.2
# 1053_at       184.2      86.4     128.4     155.2     174.4
# 117_at         54.7      35.4      31.0      33.2      14.9
# 121_at        365.2     266.1     299.3     403.0     328.5
# 1255_g_at      14.6       4.6       1.7       9.5       6.7
# 1294_at       155.1     190.1     199.9     135.2     142.5
#
# > head(phenoDat[,c(1:5,23)])
#           title geo_accession                status submission_date
# GSM364627   CO1     GSM364627 Public on Nov 03 2009     Jan 26 2009
# GSM364628   CO2     GSM364628 Public on Nov 03 2009     Jan 26 2009
# GSM364629   CO3     GSM364629 Public on Nov 03 2009     Jan 26 2009
# GSM364630   CO4     GSM364630 Public on Nov 03 2009     Jan 26 2009
# GSM364631   CO5     GSM364631 Public on Nov 03 2009     Jan 26 2009
# GSM364632   CO6     GSM364632 Public on Nov 03 2009     Jan 26 2009
#           last_update_date platform_id
# GSM364627      Aug 28 2018      GPL570
# GSM364628      Aug 28 2018      GPL570
# GSM364629      Aug 28 2018      GPL570
# GSM364630      Aug 28 2018      GPL570
# GSM364631      Aug 28 2018      GPL570
# GSM364632      Aug 28 2018      GPL570
#
#' @author ZGX
#
get_Matrix_GEO <- function(GSE_ID=NULL, outdir=tempdir(), method=c("GEOmirror", "GEOquery", "axel")){
    # GSE_ID = "GSE16879"
    eSet <- NA
    if(method[1]=="GEOmirror"){
        # 安装中国区GEO镜像
        # library(devtools)
        # devtools::install_github("jmzeng1314/GEOmirror")
        # devtools::install_github("jmzeng1314/AnnoProbe")
        # devtools::install_github("xjsun1221/tinyarray")
        # # source('http://raw.githubusercontent.com/jmzeng1314/GEOmirror/master/R/geoChina.R')
        library(GEOquery)
        library(GEOmirror)
        print("Downloading series matrix from GEO using GEOmirror ...")
        eSet <- geoChina(gse =GSE_ID, mirror = "tercent") 
        eSet <- eSet[[1]]
    }
    if(method[1]=="GEOquery"){
        library(GEOquery)
        print("Downloading series matrix from GEO using GEOquery ...")
        eSet <- getGEO(GEO = GSE_ID, filename =NULL, GSEMatrix = TRUE, AnnotGPL = FALSE, getGPL = FALSE, parseCharacteristics=FALSE)
        eSet <- eSet[[1]]
    }
    if(method[1]=="axel"){
        library(GEOquery)
        print("Downloading series matrix from GEO using axel ...")
        # 获取下载链接
        stub <- gsub("\\d{1,3}$", "nnn", GSE_ID, perl = TRUE)
        gseurl <- "https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/%s"
        myurl <- sprintf(gseurl, stub, GSE_ID, paste0(GSE_ID, "_series_matrix.txt.gz"))
        destfile <- paste0(outdir, paste(GSE_ID, "_series_matrix.txt.gz", sep = ""))
        # 设置下载命令并运行
        cmd_str <- paste("axel -n20", myurl, "--output", destfile)
        run_res <- system(cmd_str)
        if(run_res==0){
            eSet <- getGEO(GEO = NULL, filename =destfile, GSEMatrix = TRUE, AnnotGPL = FALSE, getGPL = FALSE, parseCharacteristics=FALSE)
        }else{
            return(NA)
        }
    }
    # 提取数据
    data_matrix <- exprs(eSet)
    phenoDat <- pData(eSet)
    return(list(data_matrix=data_matrix, phenoDat=phenoDat))
}
