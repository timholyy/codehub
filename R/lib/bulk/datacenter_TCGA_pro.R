#' @TODO 数据中心TCGA数据预处理：处理指定癌症的FPKM表达谱（ID转换以及log2处理）并提取临床信息
#' @description 临床信息只保留对应癌症且有表达的肿瘤样本，表达谱保留包含tumor_type类型的肿瘤样本和癌旁样本(默认是11A)
#' @title ### 数据中心TCGA癌症表达谱处理
#' @param cancer 字符串，TCGA癌症简写，比如BRCA，一次只能填写一个
#' @param tumor_type  字符串向量，保留的肿瘤样本类型
# tissue.code; shortLetterCode; tissue.definition
# 01; TP; Primary Tumor
# 02; TR; Recurrent Tumor
# 03; TB; Primary Blood Derived Cancer - Peripheral Blood
# 04; TRBM; Recurrent Blood Derived Cancer - Bone Marrow
# 05; TAP; Additional - New Primary
# 06; TM; Metastatic
# 07; TAM; Additional Metastatic
# 08; THOC; Human Tumor Original Cells
# 09; TBM; Primary Blood Derived Cancer - Bone Marrow
#' @param gene_type 字符串，提取的表达谱类型，包括protein_coding、lncRNA、miRNA等；如果为NULL，则保留全部类型的表达数据
#' @param gene_map *data.frame*，id、name、type的对应关系；至少包含`id`、`gene_name`、`gene_type`三列；可以通过`get_map`函数获得
#' @return *list* , 包含三个元素：
#' - `data_exprs` 表达谱信息
#' - `data_clinical` 样本临床信息，包括生存信息
#' - `data_pdata` 样本tumor/normal分类信息
#' @usage res <- datacencer_TCGA_pro(cancer = "LUAD", tumor_type = c("01A"), gene_type = c("protein_coding"), gene_map = get_map())
#' @author *CY*
#'
datacenter_TCGA_pro <- function(cancer = NULL, tumor_type = c("01A"), gene_type = c("protein_coding"), gene_map = NULL, fun = "median") {
    library(tidyverse)
    load(file.path(Data_Center, "TCGA_secondary/data_survival/data_survival.RData"))
    load(file.path(Data_Center, "TCGA", paste0("TCGA-", cancer), "data_exprs_FPKM.RData"))
    data_exprs_FPKM <- log2(data_exprs_FPKM + 1) %>% as.data.frame()
    colnames(data_exprs_FPKM) <- lapply(colnames(data_exprs_FPKM), function(x) {
        substring(x, 1, 16)
    }) %>% unlist()
    # 筛选肿瘤样本和对照样本
    index <- lapply(colnames(data_exprs_FPKM), function(x) {
        substring(x, 14, 16)
    }) %>% unlist() %in% c(tumor_type, "11A")
    data_exprs_FPKM <- data_exprs_FPKM[, index]
    # 去除重复样本
    select_sam <- lapply(colnames(data_exprs_FPKM), function(x) {
        nchar(x)
    }) %>% unlist()
    data_exprs_FPKM <- data_exprs_FPKM[, select_sam == 16]
    # ID转换成symbol
    exp <- exp_martix_id_convert_extract(input = data_exprs_FPKM, gene_map = gene_map, type = gene_type, fun = fun)
    clin <- map_dfr(tumor_type, function(x) {
        res <- data_survival %>%
            mutate(sample = paste0(bcr_patient_barcode, "-", x)) %>%
            filter(sample %in% colnames(exp), type %in% cancer)
        return(res)
    })
    pdata <- data.frame(sample = colnames(exp), Group = lapply(colnames(exp), function(x) {
        substring(x, 14, 16)
    }) %>% unlist()) %>%
        mutate(Group = ifelse(Group %in% tumor_type, "Tumor", "Normal"))
    tumor_exp <- exp[, pdata %>% filter(Group == "Tumor") %>% pull(sample)]
    # 返回结果
    return(list(data_exprs = exp, data_clinical = clin, data_pdata = pdata, tumor_exprs = tumor_exp))
}
