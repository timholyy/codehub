#' @TODO 下载TCGA数据 - 表型数据
#' @param out_home TCGA数据根目录
#' @returnType data.frame
#' @return 输出全部收录的癌症类型的亚型
#'
# > head(data_subtypes)
#   pan.samplesID cancer.type                         Subtype_mRNA
# 1  TCGA-OR-A5J1         ACC steroid-phenotype-high+proliferation
# 2  TCGA-OR-A5J2         ACC steroid-phenotype-high+proliferation
# 3  TCGA-OR-A5J3         ACC               steroid-phenotype-high
# 4  TCGA-OR-A5J4         ACC                                 <NA>
# 5  TCGA-OR-A5J5         ACC               steroid-phenotype-high
# 6  TCGA-OR-A5J6         ACC                steroid-phenotype-low
#     Subtype_DNAmeth Subtype_protein Subtype_miRNA Subtype_CNA
# 1         CIMP-high              NA       miRNA_1       Quiet
# 2          CIMP-low               1       miRNA_1       Noisy
# 3 CIMP-intermediate               3       miRNA_6 Chromosomal
# 4         CIMP-high              NA       miRNA_6 Chromosomal
# 5 CIMP-intermediate              NA       miRNA_2 Chromosomal
# 6          CIMP-low               2       miRNA_1       Noisy
#   Subtype_Integrative Subtype_other      Subtype_Selected
# 1                COC3           C1A         ACC.CIMP-high
# 2                COC3           C1A          ACC.CIMP-low
# 3                COC2           C1A ACC.CIMP-intermediate
# 4                <NA>          <NA>         ACC.CIMP-high
# 5                COC2           C1A ACC.CIMP-intermediate
# 6                COC1           C1B          ACC.CIMP-low
#
#' @author ZGX
#
download_subtypes_data <- function(out_home="~/Documents/Data/TCGA/"){
    library(TCGAbiolinks)
    subtypes <- PanCancerAtlas_subtypes()
    data_subtypes <- as.data.frame(subtypes)
    # Previously published TCGA molecular subtypes from multiple tumor types were collected and compiled into a single matrix. A total of 7,734 TCGA 
    # samples were annotated with with molecular subtypes based on TCGA Research Network tumor-specific publications for the following tumor types: 
    # ACC, AML, BLCA, BRCA, LGG/GBM, Pan-GI (ESCA/STAD/COAD/READ), HNSC, KICH, KIRC, KIRP, LIHC, LUAD, LUSC, OVCA, PCPG, PRAD, SKCM, THCA, UCEC, 
    # and UCS, with publication sources detailed on 
    # http://bioinformaticsfmrp.github.io/TCGAbiolinks/subtypes.html. 
    # The unified patient-centric matrix contains a comprehensive collection of the subtypes by molecular platform. Each column contains subtype 
    # assignments of a particular molecular platform (e.g., mRNA, DNA methylation, protein). We selected the most prominent subtype classification of 
    # a particular tumor type based on the corresponding paper recommendation and stored this information in column "Subtype_Selected". The subtype 
    # collection matrix and the bibliography associated with them are available within TCGAbiolinks on R/Bioconductor (Colaprico et al., 2016) and using
    # the TCGAbiolinksGUI (Silva et al., 2016). The function "PanCancerAtlas_subtypes()" provides full access to the curated matrix used for this study. 
    # The "Subtype_Selected" column was used for molecular subtypes in this study.
    # Ref: The Immune Landscape of Cancer. Immunity. 2018
    save(data_subtypes, file=paste0(out_home, "data_subtypes.RData"))
}
