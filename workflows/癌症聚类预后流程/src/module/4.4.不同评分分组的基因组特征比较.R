rm(list=ls())
# 导入函数
libSources <- list.files("/Pub/Users/cuiye/RCodes/UserCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources,source))
source("src/0.config.R",local = TRUE)
conflict_prefer("between", "dplyr",quiet = TRUE)
# 设置结果路径
od = "results/4.score/genome/"
suppressWarnings(dir.create(od,recursive=TRUE))

# 导入数据
load("results/2.model/signature/train_model_res.RData")

# TMB
data_tmb <- read.delim(file = "/Pub/Data/Data_Center/TCGA_secondary/The_Immune_Landscape_of_Cancer/mutation-load_updated.txt", check.names = FALSE) %>% 
    dplyr::filter(Cohort %in% parameter_list$cancer[1]) %>% 
    dplyr::mutate(sample = str_c(Tumor_Sample_ID, "A"), `log2(TMB)` = log2(`Non-silent per Mb` / 40),.before = 1)
data_tmb[1:5,1:5]
# TCR
data_tcr <- read.delim(file = "/Pub/Data/Data_Center/TCGA_secondary/The_Immune_Landscape_of_Cancer/mitcr_sampleStatistics_20160714.tsv", check.names = FALSE) %>% 
    filter(Study %in% parameter_list$cancer[1]) %>% 
    mutate(sample = `SampleBarcode`, `log2(TCR)` = log2(`totTCR_reads`),.before = 1)
data_tcr[1:5,1:5]
# HRD
data_hrd <- read.delim(file = "/Pub/Data/Data_Center/TCGA_secondary/The_Immune_Landscape_of_Cancer/TCGA.HRD_withSampleID.txt", check.names = FALSE) %>% 
    mutate(sample = str_c(sampleID, "A"), `log2(HRD)` = log2(`HRD`),.before = 1)
data_hrd[1:5,1:5]
dt = train_model_res$Group %>% 
    rownames_to_column("sample")
data = reduce(list(dt,data_tmb,data_tcr,data_hrd),full_join,by="sample")
data  %<>% 
    dplyr::select(sample, `log2(TMB)`, `log2(TCR)`, `log2(HRD)`) %>% 
    drop_na() %>% 
    distinct(sample,.keep_all = T)

gr =train_model_res$Group
colnames(gr) = "Score"
source("src/functions/v_characteristics_plot_by_group.R",local = TRUE)
v_characteristics_plot_by_group(
    characteristics_score = data,
    Group =  gr,
    od = od, 
    type = "genomic",
    heatplot_by_scale = TRUE, 
    cluster_rows = TRUE
)
