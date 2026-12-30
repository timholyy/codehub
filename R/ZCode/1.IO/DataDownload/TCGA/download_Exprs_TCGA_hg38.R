#' @TODO 下载TCGA数据 - 转录组数据 (RNA-seq)
#' @param cancer_type TCGA project name, e.g. "TCGA-LIHC"
#' @param out_home TCGA数据根目录
#' @param files.per.chunk 一次下载包含的文件个数，越大越快（存疑，似乎并没有快到哪里去）
#' @param sample.type 下载样本类型，可选的包括"Primary Tumor"("Primary solid Tumor"这个似乎是废弃的用法了)
# sample.type 	A sample type to filter the files to download 	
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
        # 10; NB; Blood Derived Normal
        # 11; NT; Solid Tissue Normal
        # 12; NBC; Buccal Cell Normal
        # 13; NEBV; EBV Immortalized Normal
        # 14; NBM; Bone Marrow Normal
        # 20; CELLC; Control Analyte
        # 40; TRB; Recurrent Blood Derived Cancer - Peripheral Blood
        # 50; CELL; Cell Lines
        # 60; XP; Primary Xenograft Tissue
        # 61; XCL; Cell Line Derived Xenograft Tissue
#' @returnType NULL
#' @return NULL
#'
#' @author ZGX
#


download_Exprs_TCGA_hg38 <- function(cancer_type=NULL, out_home="~/Documents/Data/TCGA/", files.per.chunk=100){
    # http://www.bioconductor.org/packages/release/bioc/vignettes/TCGAbiolinks/inst/doc/download_prepare.html
    library(TCGAbiolinks)
    library(dplyr)
    library(DT)
    library(SummarizedExperiment)
    # 确保输出目录存在
    checkDir(paste0(out_home, cancer_type))
    # 设定输出文件路径
    out_count <- paste0(out_home, cancer_type, "/data_exprs_count.RData")
    out_FPKM <- paste0(out_home, cancer_type, "/data_exprs_FPKM.RData")
    out_FPKM_UQ <- paste0(out_home, cancer_type, "/data_exprs_FPKM_UQ.RData")
    # 下载 read counts
    if(!file.exists(out_count)){
        print(paste("Downloading transcriptome Profiling (HTSeq - Counts) for", cancer_type, "..."))
        query_tmp <- GDCquery(project=cancer_type, legacy=FALSE, data.category = "Transcriptome Profiling", experimental.strategy="RNA-Seq",
            data.type = "Gene Expression Quantification", workflow.type = "HTSeq - Counts")#, sample.type=sample.type)
        GDCdownload(query=query_tmp, method = "api", files.per.chunk = files.per.chunk, directory=paste0(out_home, "GDCdata"))
        expdat <- GDCprepare(query=query_tmp, directory=paste0(out_home, "GDCdata"))
        data_exprs_count <- assay(expdat)
        save(data_exprs_count, file=out_count)
    }
    # 下载 FPKM
    if(!file.exists(out_FPKM)){
        print(paste("Downloading transcriptome Profiling (FPKM) for", cancer_type, "..."))
        query_tmp3 <- GDCquery(project=cancer_type, legacy=FALSE, data.category = "Transcriptome Profiling", experimental.strategy="RNA-Seq",
            data.type = "Gene Expression Quantification", workflow.type = "HTSeq - FPKM")#, sample.type=sample.type)
        GDCdownload(query=query_tmp3, method = "api", files.per.chunk = files.per.chunk, directory=paste0(out_home, "GDCdata"))
        expdat3 <- GDCprepare(query=query_tmp3, directory=paste0(out_home, "GDCdata"))
        data_exprs_FPKM <- assay(expdat3)
        save(data_exprs_FPKM, file=out_FPKM)
    }
    # how FPKM and FPKM-UQ are calculated (https://docs.gdc.cancer.gov/Encyclopedia/pages/HTSeq-FPKM-UQ/)
    # FPKM = [RMg * 10^9 ] / [RMt * L]
    # FPKM-UQ = [RMg * 10^9 ] / [RM75 * L]
        # RMg: The number of reads mapped to the gene
        # RMt: The total number of read mapped to protein-coding sequences in the alignment
        # RM75: The number of read mapped to the 75th percentile gene in the alignment.
        # L: The length of the gene in base pairs
    # https://gdc.cancer.gov/resources-tcga-users/legacy-archive-tcga-tag-descriptions
    # 下载 FPKM-UQ
    if(!file.exists(out_FPKM_UQ)){
        print(paste("Downloading transcriptome Profiling (FPKM-UQ) for", cancer_type, "..."))
        query_tmp2 <- GDCquery(project=cancer_type, legacy=FALSE, data.category = "Transcriptome Profiling", experimental.strategy="RNA-Seq",
            data.type = "Gene Expression Quantification", workflow.type = "HTSeq - FPKM-UQ")#, sample.type=sample.type)
        GDCdownload(query=query_tmp2, method = "api", files.per.chunk = files.per.chunk, directory=paste0(out_home, "GDCdata"))
        expdat2 <- GDCprepare(query=query_tmp2, directory=paste0(out_home, "GDCdata"))
        data_exprs_FPKM_UQ <- assay(expdat2)
        save(data_exprs_FPKM_UQ, file=out_FPKM_UQ)
    }
    return(NULL)
}

