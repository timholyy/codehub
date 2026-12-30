#' @TODO 下载TCGA数据 - 临床数据 & 治疗数据(放化疗)
#' @param cancer_type TCGA project name, e.g. "TCGA-LIHC"
#' @param out_home TCGA数据根目录
#' @returnType NULL
#' @return NULL
#'
#' @author ZGX
#
download_clinical_data <- function(cancer_type=NULL, out_home="~/Documents/Data/TCGA/"){
    # 确保输出目录存在
    checkDir(paste0(out_home, cancer_type))
    # In GDC database the clinical data can be retrieved from different sources:
    #     indexed clinical: a refined clinical data that is created using the XML files.
    #     XML files: original source of the data
    #     BCR Biotab: tsv files parsed from XML files
    # There are two main differences between the indexed clinical and XML files:
    #     XML has more information: radiation, drugs information, follow-ups, biospecimen, etc. So the indexed one is only a subset of the XML files
    #     The indexed data contains the updated data with the follow up information. For example: if the patient is alive in the first time clinical data was collect and the in the next follow-up he is dead, the indexed data will show dead. The XML will have two fields, one for the first time saying he is alive (in the clinical part) and the follow-up saying he is dead.
    #
    # Other useful clinical information available are:
    #     Tissue slide image
    #     Pathology report - Slide image
    library(TCGAbiolinks)
    library(dplyr)
    library(DT)
    # data_clinical <- GDCquery_clinic(project = cancer_type, type = "clinical")
    # save(data_clinical, file=paste0(out_home, cancer_type, "/data_clinical.RData"))
    
    # 设定输出文件路径
    out_clinical <- paste0(out_home, cancer_type, "/data_clinical.RData")
    out_drug <- paste0(out_home, cancer_type, "/data_drug.RData")
    out_radiation <- paste0(out_home, cancer_type, "/data_radiation.RData")
    # 检查文件是否存在
    file_exists_bool <- file.exists(c(out_clinical, out_drug, out_radiation))

    if(!all(file_exists_bool)){
        # 下载临床数据 -- Clinical indexed data (same as showed in the data portal)
        print(paste("Downloading clinical (same as showed in the data portal) and treatment data for", cancer_type, "..."))
        query_tmp <- GDCquery(project=cancer_type, data.category = "Clinical", file.type = "xml")
        GDCdownload(query=query_tmp, method = "api", directory=paste0(out_home, "GDCdata"))
        if(!file_exists_bool[1]){
            data_clinical <- GDCprepare_clinic(query=query_tmp, clinical.info="patient", directory=paste0(out_home, "GDCdata"))
            save(data_clinical, file=out_clinical)
        }
        if(!file_exists_bool[1]){
            data_drug <- GDCprepare_clinic(query=query_tmp, clinical.info="drug", directory=paste0(out_home, "GDCdata"))
            save(data_drug, file=paste0(out_home, cancer_type, "/data_drug.RData"))
        }
        if(!file_exists_bool[1]){
            data_radiation <- GDCprepare_clinic(query=query_tmp, clinical.info="radiation", directory=paste0(out_home, "GDCdata"))
            save(data_radiation, file=paste0(out_home, cancer_type, "/data_radiation.RData"))
        }
    }
    return(NULL)
}
# data_admin <- GDCprepare_clinic(query=query_tmp, clinical.info="admin", directory=paste0(out_home, "GDCdata"))
# data_clinical_list <- list(patient=data_clinical, drug=data_drug, radiation=data_radiation, admin=data_admin)
# save(data_clinical_list, file=paste0(out_home, cancer_type, "/data_clinical_list.RData"))

# In GDC database the clinical data can be retrieved from different sources:

#     indexed clinical: a refined clinical data that is created using the XML files.
#     XML files: original source of the data
#     BCR Biotab: tsv files parsed from XML files

# There are two main differences between the indexed clinical and XML files:

#     XML has more information: radiation, drugs information, follow-ups, biospecimen, etc. So the indexed one is only a subset of the XML files
#     The indexed data contains the updated data with the follow up information. For example: if the patient is alive in the first time clinical data was collect and the in the next follow-up he is dead, the indexed data will show dead. The XML will have two fields, one for the first time saying he is alive (in the clinical part) and the follow-up saying he is dead.
