#!/usr/lib/R/bin/Rscript
library(ggplot2)
argv <- commandArgs(TRUE)
#in_file <- "RPKM.F0_vs_F7.DESeq.txt"
in_file <- argv[1]
prefix <- argv[2]
df <- read.table(in_file, sep = "\t", 
                 stringsAsFactors = F, quote = "", header = T)
df <- df[complete.cases(df[,(ncol(df) - 1)]),]
miR <- df[,1]
df <- df[, -1]
f <- function(x){
    ifelse((((x[5] > 1) || (x[5] < -1)) && (x[6] < 0.05)), "DE miRNA", "No Diff")
}
df$threshold <- apply(df, 1, f)
q <- ggplot(df, aes(log2FoldChange, -log10(pval), color = threshold)) +
    geom_point(alpha=0.6, size=1) +
    xlim(c(-10, 10)) + 
    ylim(c(0, 10)) +
    xlab("log2(Fold Change)") + ylab("-log10(p-value)") +
    geom_vline(x = 1, linetype = "dashed", size = 0.25, alpha = 0.3) +
    geom_vline(x = -1, linetype = "dashed", size = 0.25, alpha = 0.3) +
    geom_hline(y = -log10(0.05), linetype = "dashed", size = 0.25, alpha = 0.3) +
    theme(legend.title = element_blank())
ggsave(paste0(prefix, "_Volcano_Plot.pdf"), width = 7, height = 5.8)
ggsave(paste0(prefix, "_Volcano_Plot.png"), width = 7, height = 5.8)

df$log2AverageIntensity <- 0.5 * log2(df$baseMeanA * df$baseMeanB)
q <- ggplot(df, aes(log2AverageIntensity, log2FoldChange, color = threshold)) +
    geom_point(alpha=0.6, size=1) +
    ylim(c(-10, 10)) + 
    #ylim(c(0, 10)) +
    xlab("A") + ylab("M") +
    #geom_vline(x = 1, size = 0.05, alpha = .5) +
    #geom_vline(x = -1, size = 0.05, alpha = .5) +
    #geom_hline(y = -log10(0.05), size = 0.05, alpha = .5) +
    theme(legend.title = element_blank())
ggsave(paste0(prefix, "_MA.pdf"), width = 7, height = 5)
ggsave(paste0(prefix, "_MA.png"), width = 7, height = 5)

df <- cbind(miR, df)
df$threshold <- NULL
#write.table(df, in_file, sep = "\t", quote = F, row.names = F)
