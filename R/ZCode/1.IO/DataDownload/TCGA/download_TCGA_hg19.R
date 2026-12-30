# # ======================================================================================================================
# # 数据准备
# # ======================================================================================================================







#' @TODO 下载TCGA数据 - 转录组数据 (RNA-seq)
#' @param cancer_type TCGA project name, e.g. "TCGA-LIHC"
#' @param out_home TCGA数据根目录
#' @param files.per.chunk 一次下载包含的文件个数，越大越快（存疑，似乎并没有快到哪里去）
#' @returnType NULL
#' @return NULL
#'
#' @author ZGX
#
download_Exprs_TCGA_hg19 <- function(cancer_type=NULL, out_home="~/Documents/Data/TCGA/", files.per.chunk=100){
    # # http://www.bioconductor.org/packages/release/bioc/vignettes/TCGAbiolinks/inst/doc/download_prepare.html
    # library(TCGAbiolinks)
    # library(dplyr)
    # library(DT)
    # library(SummarizedExperiment)
    # # 确保输出目录存在
    # checkDir(paste0(out_home, cancer_type))
    # # 下载 read counts
    # print(paste("Downloading transcriptome Profiling (HTSeq - Counts) for", cancer_type, "..."))
    # query_tmp <- GDCquery(project=cancer_type, legacy=FALSE, data.category = "Transcriptome Profiling", experimental.strategy="RNA-Seq",
    #     data.type = "Gene Expression Quantification", workflow.type = "HTSeq - Counts")
    # GDCdownload(query=query_tmp, method = "api", files.per.chunk = files.per.chunk, directory=paste0(out_home, "GDCdata"))
    # expdat <- GDCprepare(query=query_tmp, directory=paste0(out_home, "GDCdata"))
    # data_exprs_count <- assay(expdat)
    # save(data_exprs_count, file=paste0(out_home, cancer_type, "/data_exprs_count.RData"))
    # # 下载 FPKM-UQ
    # print(paste("Downloading transcriptome Profiling (FPKM-UQ) for", cancer_type, "..."))
    # query_tmp2 <- GDCquery(project=cancer_type, legacy=FALSE, data.category = "Transcriptome Profiling", experimental.strategy="RNA-Seq",
    #     data.type = "Gene Expression Quantification", workflow.type = "HTSeq - FPKM-UQ")
    # GDCdownload(query=query_tmp2, method = "api", files.per.chunk = files.per.chunk, directory=paste0(out_home, "GDCdata"))
    # expdat2 <- GDCprepare(query=query_tmp2, directory=paste0(out_home, "GDCdata"))
    # data_exprs_FPKM_UQ <- assay(expdat2)
    # save(data_exprs_FPKM_UQ, file=paste0(out_home, cancer_type, "/data_exprs_FPKM_UQ.RData"))
    # # 下载 FPKM
    # print(paste("Downloading transcriptome Profiling (FPKM) for", cancer_type, "..."))
    # query_tmp3 <- GDCquery(project=cancer_type, legacy=FALSE, data.category = "Transcriptome Profiling", experimental.strategy="RNA-Seq",
    #     data.type = "Gene Expression Quantification", workflow.type = "HTSeq - FPKM")
    # GDCdownload(query=query_tmp3, method = "api", files.per.chunk = files.per.chunk, directory=paste0(out_home, "GDCdata"))
    # expdat3 <- GDCprepare(query=query_tmp3, directory=paste0(out_home, "GDCdata"))
    # data_exprs_FPKM <- assay(expdat3)
    # save(data_exprs_FPKM, file=paste0(out_home, cancer_type, "/data_exprs_FPKM.RData"))
    # # https://gdc.cancer.gov/resources-tcga-users/legacy-archive-tcga-tag-descriptions
    # # how FPKM and FPKM-UQ are calculated (https://docs.gdc.cancer.gov/Encyclopedia/pages/HTSeq-FPKM-UQ/)
    # # FPKM = [RMg * 10^9 ] / [RMt * L]
    # # FPKM-UQ = [RMg * 10^9 ] / [RM75 * L]
    #     # RMg: The number of reads mapped to the gene
    #     # RMt: The total number of read mapped to protein-coding sequences in the alignment
    #     # RM75: The number of read mapped to the 75th percentile gene in the alignment.
    #     # L: The length of the gene in base pairs
    # return(NULL)
}


# download_TCGA_hg38 <- function(cancer_type=NULL, out_home="~/Documents/Data/TCGA/", legacy=FALSE, files.per.chunk=100){
#     # Different sources
#     # There are two available sources to download GDC data using TCGAbiolinks:
#     # GDC Legacy Archive : provides access to an unmodified copy of data that was previously stored in CGHub and in the TCGA Data Portal hosted by the TCGA Data Coordinating Center (DCC), in which uses as references GRCh37 (hg19) and GRCh36 (hg18).
#     # GDC harmonized database: data available was harmonized against GRCh38 (hg38) using GDC Bioinformatics Pipelines which provides methods to the standardization of biospecimen and clinical data.
#     library(TCGAbiolinks)
#     library(dplyr)
#     library(DT)
#     cancer_type <- "TCGA-PRAD"
#     out_home <- "~/Documents/Data/TCGA/"
#     checkDir(paste0(out_home, cancer_type))

#     # 下载临床数据
#     print(paste("Downloading clinical data for", cancer_type, "..."))
#     clinical_data <- GDCquery_clinic(project = cancer_type, type = "clinical")
#     save(clinical_data, file=paste0(out_home, cancer_type, "/clinical_data.RData"))

#     # 下载RNA-seq read counts
#     print(paste("Downloading ranscriptome Profiling (HTSeq - Counts) for", cancer_type, "..."))
#     query <- GDCquery(project = cancer_type, legacy=legacy, data.category = "Transcriptome Profiling", experimental.strategy="RNA-Seq",
#         data.type = "Gene Expression Quantification", workflow.type = "HTSeq - Counts")
#     GDCdownload(query, method = "api", files.per.chunk = files.per.chunk, directory=paste0(out_home, "GDCdata"))
#     expdat <- GDCprepare(query = query)
#     data_exprs_count <- assay(expdat)
#     save(data_exprs_count, file=paste0(out_home, cancer_type, "/data_exprs_count.RData"))

#     # how RPKM and RPKM-UQ are calculated (https://docs.gdc.cancer.gov/Encyclopedia/pages/HTSeq-FPKM-UQ/)
#     # FPKM = [RMg * 10^9 ] / [RMt * L]
#     # FPKM-UQ = [RMg * 10^9 ] / [RM75 * L]
#         # RMg: The number of reads mapped to the gene
#         # RMt: The total number of read mapped to protein-coding sequences in the alignment
#         # RM75: The number of read mapped to the 75th percentile gene in the alignment.
#         # L: The length of the gene in base pairs


#  # Gene expression aligned against hg19.
# query.exp.hg19 <- GDCquery(project = "TCGA-GBM",
#                            data.category = "Gene expression",
#                            data.type = "Gene expression quantification",
#                            platform = "Illumina HiSeq", 
#                            file.type  = "normalized_results",
#                            experimental.strategy = "RNA-Seq",
#                            barcode = c("TCGA-14-0736-02A-01R-2005-01", "TCGA-06-0211-02A-02R-2005-01"),
#                            legacy = TRUE)
# datatable(getResults(query.exp.hg19), 
#           filter = 'top',
#           options = list(scrollX = TRUE, keys = TRUE, pageLength = 5), 
#           rownames = FALSE)


  
#     # 下载Copy Number Variation数据
#     query <- GDCquery(project = cancer_type, legacy=legacy, data.category = "Copy Number Variation", data.type = "Copy Number Segment")
#     GDCdownload(query, method = "api", files.per.chunk = files.per.chunk)
#     expdat <- GDCprepare(query = query)
#     data_CNV <- assay(expdat)
#     save(data_CNV, file=paste0(out_home, cancer_type, "/data_CNV.RData"))
#     # # 下载miRNA-seq数据
#     # query <- GDCquery(project = cancer_type, legacy=legacy, data.category = "Transcriptome Profiling", 
#     #     data.type = "miRNA Expression Quantification", workflow.type = "BCGSC miRNA Profiling")
#     # GDCdownload(query, method = "api", files.per.chunk = files.per.chunk)
#     # expdat <- GDCprepare(query = query)
#     # data_exprs_count_miR <- assay(expdat)
#     # save(data_exprs_count_miR, file=paste0(out_home, cancer_type, "/data_exprs_count_miR.RData"))
#     # # 下载甲基化数据
#     # query.met <- GDCquery(project =cancer_type, legacy=legacy, data.category = "DNA methylation")
#     # GDCdownload(query.met, method = "api", files.per.chunk = files.per.chunk)
#     # expdat <- GDCprepare(query = query)
#     # data_DNAme <- assay(expdat)
#     # save(data_DNAme, file=paste0(out_home, cancer_type, "/data_DNAme.RData"))
# }

# # http://www.bioconductor.org/packages/release/bioc/vignettes/TCGAbiolinks/inst/doc/query.html
#     # Searching arguments
#     # data.category 	A valid project (see list with TCGAbiolinks:::getProjectSummary(project)) 	
#     # data.type 	A data type to filter the files to download 	
#     # workflow.type 	GDC workflow type 	
#         # Data.category; Data.type; Workflow Type; Platform
#         # Transcriptome Profiling; Gene Expression Quantification; HTSeq - Counts; 
#         # Transcriptome Profiling; Gene Expression Quantification; HTSeq - FPKM; 
#         # Transcriptome Profiling; Gene Expression Quantification; HTSeq - FPKM-UQ; 
#         # Transcriptome Profiling; Gene Expression Quantification; STAR - Counts; 
#         # Transcriptome Profiling; Isoform Expression Quantification; -; 
#         # Transcriptome Profiling; miRNA Expression Quantification; -; 
#         # Transcriptome Profiling; Splice Junction Quantification; ; 
#         # Copy number variation; Copy Number Segment; ; 
#         # Copy number variation; Masked Copy Number Segment; ; 
#         # Copy number variation; Gene Level Copy Number Scores; ; 
#         # Simple Nucleotide Variation; Masked Somatic Mutation; MuSE Variant Aggregation and Masking; 
#         # Simple Nucleotide Variation; Masked Somatic Mutation; MuTect2 Variant Aggregation and Masking; 
#         # Simple Nucleotide Variation; Masked Somatic Mutation; SomaticSniper Variant Aggregation and Masking; 
#         # Simple Nucleotide Variation; Masked Somatic Mutation; VarScan2 Variant Aggregation and Masking; 
#         # Raw Sequencing Data; -; ; 
#         # Biospecimen; Slide Image; ; 
#         # Biospecimen; Biospecimen Supplement; ; 
#         # Clinical; -; ; 
#         # DNA Methylation; Methylation Beta Value; ; Illumina Human Methylation 450
#         # DNA Methylation; Methylation Beta Value; ; Illumina Human Methylation 27
#     # legacy 	Search in the legacy repository 	
#     # access 	Filter by access type. Possible values: controlled, open 	
#     # platform 	Example: 	
#         # CGH- 1x1M_G4447A 	IlluminaGA_RNASeqV2
#         # AgilentG4502A_07 	IlluminaGA_mRNA_DGE
#         # Human1MDuo 	HumanMethylation450
#         # HG-CGH-415K_G4124A 	IlluminaGA_miRNASeq
#         # HumanHap550 	IlluminaHiSeq_miRNASeq
#         # ABI 	H-miRNA_8x15K
#         # HG-CGH-244A 	SOLiD_DNASeq
#         # IlluminaDNAMethylation_OMA003_CPI 	IlluminaGA_DNASeq_automated
#         # IlluminaDNAMethylation_OMA002_CPI 	HG-U133_Plus_2
#         # HuEx- 1_0-st-v2 	Mixed_DNASeq
#         # H-miRNA_8x15Kv2 	IlluminaGA_DNASeq_curated
#         # MDA_RPPA_Core 	IlluminaHiSeq_TotalRNASeqV2
#         # HT_HG-U133A 	IlluminaHiSeq_DNASeq_automated
#         # diagnostic_images 	microsat_i
#         # IlluminaHiSeq_RNASeq 	SOLiD_DNASeq_curated
#         # IlluminaHiSeq_DNASeqC 	Mixed_DNASeq_curated
#         # IlluminaGA_RNASeq 	IlluminaGA_DNASeq_Cont_automated
#         # IlluminaGA_DNASeq 	IlluminaHiSeq_WGBS
#         # pathology_reports 	IlluminaHiSeq_DNASeq_Cont_automated
#         # Genome_Wide_SNP_6 	bio
#         # tissue_images 	Mixed_DNASeq_automated
#         # HumanMethylation27 	Mixed_DNASeq_Cont_curated
#         # IlluminaHiSeq_RNASeqV2 	Mixed_DNASeq_Cont
#     # file.type 	To be used in the legacy database for some platforms, to define which file types to be used. 	
#     # barcode 	A list of barcodes to filter the files to download 	
#     # experimental.strategy 	Filter to experimental strategy. 
#         # Harmonized: WXS, RNA-Seq, miRNA-Seq, Genotyping Array. 
#         # Legacy: WXS, RNA-Seq, miRNA-Seq, Genotyping Array, DNA-Seq, Methylation array, Protein expression array, WXS,CGH array, VALIDATION, Gene expression array,WGS, MSI-Mono-Dinucleotide Assay, miRNA expression array, Mixed strategies, AMPLICON, Exon array, Total RNA-Seq, Capillary sequencing, Bisulfite-Seq 	
#     # sample.type 	A sample type to filter the files to download 	
#         # tissue.code; shortLetterCode; tissue.definition
#         # 01; TP; Primary Tumor
#         # 02; TR; Recurrent Tumor
#         # 03; TB; Primary Blood Derived Cancer - Peripheral Blood
#         # 04; TRBM; Recurrent Blood Derived Cancer - Bone Marrow
#         # 05; TAP; Additional - New Primary
#         # 06; TM; Metastatic
#         # 07; TAM; Additional Metastatic
#         # 08; THOC; Human Tumor Original Cells
#         # 09; TBM; Primary Blood Derived Cancer - Bone Marrow
#         # 10; NB; Blood Derived Normal
#         # 11; NT; Solid Tissue Normal
#         # 12; NBC; Buccal Cell Normal
#         # 13; NEBV; EBV Immortalized Normal
#         # 14; NBM; Bone Marrow Normal
#         # 20; CELLC; Control Analyte
#         # 40; TRB; Recurrent Blood Derived Cancer - Peripheral Blood
#         # 50; CELL; Cell Lines
#         # 60; XP; Primary Xenograft Tissue
#         # 61; XCL; Cell Line Derived Xenograft Tissue
