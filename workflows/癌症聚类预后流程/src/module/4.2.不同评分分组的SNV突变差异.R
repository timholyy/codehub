rm(list=ls())
# 导入函数
libSources <- list.files("/Pub/Users/cuiye/RCodes/UserCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources,source))
source("src/0.config.R",local = TRUE)
conflict_prefer("between", "dplyr",quiet = TRUE)

# 设置结果路径
od = "results/4.score/mutation/"
suppressWarnings(dir.create(od,recursive=TRUE))
load("results/2.model/signature/train_model_res.RData")
source("/Pub/Users/cuiye/RCodes/CodeLib/4.Plotting/genomic_visual/Oncoprint/getOncoPrint.R",local = TRUE)
source("/Pub/Users/cuiye/RCodes/CodeLib/4.Plotting/genomic_visual/Oncoprint/getData_OncoPrint.R",local = TRUE)

# SNV突变数据
load(paste0("/Pub/Data/Data_Center/TCGA/TCGA-", parameter_list$cancer[1], "/data_SNV.RData"))
use_sample <- table(data_SNV$Tumor_Sample_Barcode) %>%
    as.data.frame() %>%
    filter(Freq < 1000) %>%
    pull(Var1) %>%
    as.character()
data_OncoPrint <- data_SNV %>%
    mutate(sample = str_sub(Tumor_Sample_Barcode, start = 1, end = 16)) %>%
    filter(
        Tumor_Sample_Barcode %in% use_sample,
        !Variant_Classification %in% c("3'UTR", "5'UTR", "Intron", "Silent", "3'Flank", "5'Flank", "IGR"),
        sample %in% rownames(train_model_res$Group)
    ) %>%
    getData_OncoPrint(input = ., patients = "sample")
infor <- data_OncoPrint %>%
    apply(., 2, function(x) {
        return(ifelse(is.na(x), "WT", "Mut"))
    }) %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column("sample") %>%
    merge(., train_model_res$Group %>% as.data.frame() %>% rownames_to_column("sample"))
# 不同分组基因SNV突变fisher检验
group_gene_fisher <- map_dfr(colnames(infor)[2:ncol(infor) - 1], function(x) {
    dat <- infor %>% dplyr::select(all_of(x), Group)
    pval <- dat %>%
        table() %>%
        chisq.test(., simulate.p.value = T) %>%
        .$p.val
    if (is.nan(pval)) {
        res <- data.frame(gene = x, fisher_pval = NA)
    } else {
        res <- data.frame(gene = x, fisher_pval = pval)
    }
    return(res)
}) %>% arrange(`fisher_pval`)

write.table(group_gene_fisher, file = str_glue("{od}/SupplementaryTable_group_gene_snv_fisher.txt"), quote = F, row.names = F, col.names = T, sep = "\t")

mut_type <- c(
    "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
    "Missense_Mutation", "Nonsense_Mutation", "Splice_Region", "Translation_Start_Site", "Splice_Site"
)
# 筛选在分组间存在差异的基因
filter_group_gene_fisher <- group_gene_fisher %>% dplyr::filter(fisher_pval < 0.05)
source("/Pub/Data/Code_Center/CodeLib/4.Plotting/Colors/getColor_palette.R")
source("/Pub/Data/Code_Center/CodeLib/1.IO/file_manipulate/checkDir.R")
# 画图
if(T)
{
    if (nrow(filter_group_gene_fisher) > 0) {
    if (nrow(filter_group_gene_fisher) >= 10) {
        n <- 10
    } else {
        n <- nrow(filter_group_gene_fisher)
    }
    genelist <- filter_group_gene_fisher %>%
        head(., n = n) %>%
        pull(gene)
    lapply(unique(train_model_res$Group$Group), function(x) {
        getOncoPrint(
            inputData_OncoPrint = data_OncoPrint[genelist, infor %>% filter(`Group` == x) %>% pull(sample)],
            mutType = mut_type, 
            outfile = str_glue("{od}/Figure_diff_snv_in_{x}.pdf"),
            width = 6, height = 3, 
            #row_order = genelist, 
            #column_title = str_glue("{x} Mutation Landscape")
        )
    })
}
}
