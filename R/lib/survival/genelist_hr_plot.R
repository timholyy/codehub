#' @TODO 统计基因集在TCGA各癌症中的预后情况
#' @title ### 统计基因集在TCGA各癌症中的预后情况
#' @param genelist 给定基因列表
#' "MCM4"     "FEN1"     "MCM2"     "MCM6"     "RFC4"     "POLE2"    "RNASEH2A"
#' @param cancer_list TCGA癌症名称，默认全部33种癌症
#' @param timetype 生存时间类型，默认全部OS、DSS、DFI、PFI
#' @param od 结果输出路径
#' @param setname 基因集名称，用于命名输出图片
#' @param under_file 底层文件，要求包含列名gene、pvalue、HR、timetype、cancertype；默认为 NULL（必须显式提供）
#' @return *null*
#' @examples genelist_hr_plot(genelist = x_gene, od = "./result/")
#' @author *CY*
#'
genelist_hr_plot <- function(genelist = NULL, cancer_list = c("ACC","BLCA","BRCA","CESC","CHOL","COAD","DLBC","ESCA","GBM","HNSC","KICH","KIRC","KIRP","LAML","LGG","LIHC","LUAD","LUSC","MESO","OV","PAAD","PCPG","PRAD","READ","SARC","SKCM","STAD","TGCT","THCA","THYM","UCEC","UCS","UVM"), 
    timetype = c("OS", "DSS","DFI","PFI"), od = NULL, setname = NULL, under_file = NULL) {
    if (is.null(under_file)) stop("under_file 为 NULL：请提供包含 gene/pvalue/HR/timetype/cancertype 列的底表路径（原服务器路径 /Pub/Users/cuiye/projects/genelist_hr_cancer/data/all_cancer.txt）")
    library(tidyverse)
    if (!dir.exists(od)) {
        dir.create(od)
    }
    coding_hr_bygroup <- data.table::fread(file = under_file, data.table=FALSE)
    for (i in timetype) {
        data <- coding_hr_bygroup %>% mutate(pvalue = as.numeric(pvalue), HR = as.numeric(HR)) %>% 
            mutate(Prognostic = case_when((pvalue < 0.05 & HR > 1) ~ "Risk", (pvalue < 0.05 & HR < 1) ~ "Favorable", (pvalue >= 0.05 | is.na(pvalue)) ~ "abandon"), pvalue = case_when(pvalue <= 0.001 ~ "pvalue < 0.001", (pvalue > 0.001 & pvalue <= 0.01) ~ "pvalue < 0.01", (pvalue > 0.01 & pvalue < 0.05) ~ "pvalue < 0.05")) %>%
            filter(gene %in% genelist, timetype %in% i)
        # 点图
        p1 <- ggplot2::ggplot(data = data, mapping = aes(x = cancertype, y = gene)) +
            geom_point(mapping = aes(color = Prognostic, size = pvalue)) +
            theme_bw(16) +
            labs(x = "", y = "") +
            scale_size_manual(values = c("pvalue < 0.001" = 6, "pvalue < 0.01" = 4, "pvalue < 0.05" = 2)) +
            theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
            scale_color_manual(values = c("Favorable" = "#377EB8", "Risk" = "#E41A1C"))
            #scale_color_gradient2(low = "#377EB8", high = "firebrick3", space = "Lab", na.value = NA, midpoint = 1)
        # 柱形图
        n <- unique(data$gene) %>% length()
        p2 <- ggplot(data = data, aes(x = cancertype, fill = Prognostic, alpha = Prognostic)) +
            geom_bar() +
            egg::theme_article(16) +
            theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
            scale_fill_manual(values = c("Risk" = "#E41A1C", "Favorable" = "#377EB8"), labels = c("Risk", "Favorable"), name = NULL) +
            labs(y = "Number of \n genes", x = "") +
            scale_alpha_manual(values = c("Risk" = 1, "Favorable" = 1, "abandon" = 0), labels = NULL, breaks = NULL)
        # 合图
        h <- length(genelist) / 20 * 2 + 6
        w <- length(cancer_list) / 2 * 1 + 6
        p <- cowplot::plot_grid(p2 + theme(plot.margin = unit(c(0.5, 0.5, -0.3, 0.5), "cm")), p1 + theme(plot.margin = unit(c(-0.3, 0.5, 0.5, 0.5), "cm")), align = "v", rel_heights = c(1, 4), ncol = 1)
        pdf(file = paste0(od, "/Figure_", setname, "_", i, ".pdf"), width = w, height = h)
        print(p)
        dev.off()
    }
    return(NULL)
}
