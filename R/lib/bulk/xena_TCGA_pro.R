#' @TODO ucsc xena TCGA数据处理
#' @title ### ucsc xena TCGA数据处理
#' @param id 输入路径，包含网站下载的GDC_phenotype.tsv.gz、htseq_fpkm.tsv.gz和survival.tsv三个文件
#' @param gene_map_file 网站下载的gencode.v22.annotation.gene.probeMap文件
#' @param cancer 癌症类型
#' @param type 提取的表达谱类型，包括protein_coding、lncRNA、miRNA等；如果为NULL，则保留全部类型的表达数据
#' @param sample_type_id type对应的数字，这里只是筛选clin，所以只需要考虑肿瘤样本，并且去掉开始的0，只写1即可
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
#' @param gene_type_file 基因类型文件
#' @return *list*
#' @examples : 
#' @author : *CY*
#'
xena_TCGA_pro <- function(id = "/pub/users/innertech/cuiy/database/TCGA", gene_map_file = "/pub/data/datacenter/Xena_TCGA_TARGET_GTEx/rawdata/gencode.v22.annotation.gene.probeMap",
                    cancer = NULL, type = c("protein_coding"), sample_type_id = c("1"), gene_type_file = "/pub/data/datacenter/TCGA_secondary/gene_type.txt") {
    # 读取map文件
    gene_map <- read.delim(file = gene_map_file, header = T, stringsAsFactors = F)
    # 读表达量文件，进行探针对应
    data <- read.delim(file = paste0(id, "/TCGA-", cancer, ".htseq_fpkm.tsv.gz"), header = TRUE, sep = "\t", as.is = TRUE)
    colnames(data) <- gsub("[.]", "-", colnames(data))
    exp1 <- data %>%
        merge(., gene_map[, c("id", "gene")], by.x = "Ensembl_ID", by.y = "id") %>%
        dplyr::select(-Ensembl_ID)
    exp2 <- exp1 %>%
        dplyr::select(-gene) %>%
        as.matrix()
    rownames(exp2) <- exp1$gene
    exp <- exp2 %>% limma::avereps()
    # 读取临床信息
    genotype <- read.delim(file = paste0(id, "/TCGA-", cancer, ".GDC_phenotype.tsv.gz"), header = T, stringsAsFactors = F) %>% dplyr::rename(`sample` = `submitter_id.samples`)
    survival <- read.delim(file = paste0(id, "/TCGA-", cancer, ".survival.tsv"), header = T, stringsAsFactors = F)
    clin <- merge(survival, genotype) %>% filter(`sample_type_id.samples` %in% sample_type_id, `vial_number` == "A")
    # 表达谱筛选样本
    id <- lapply(sample_type_id, function(x) {
        return(paste0("0", x, "A"))
    }) %>%
        unlist() %>%
        append(., "11A")
    index <- lapply(colnames(exp), function(x) {
        substring(x, 14, 16)
    }) %>% unlist() %in% id
    exp <- exp[, index]
    # 筛选基因类型
    gene_type <- read.delim(file = gene_type_file, header = TRUE)
    if (!is.null(type)) {
        gene_type <- gene_type %>% filter(gene_type %in% type)
        index <- rownames(exp) %in% gene_type$gene_name
        exp <- exp[index, ]
    }
    return(list(data_exp = exp, data_clin = clin))
}
