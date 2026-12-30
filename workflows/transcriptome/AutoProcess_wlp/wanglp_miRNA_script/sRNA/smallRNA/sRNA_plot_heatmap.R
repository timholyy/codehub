#!/usr/bin/Rscript
library(pheatmap)
argv <- commandArgs(TRUE)
DE_miR_file <- argv[1]
TPM <- argv[2]
miR <- readLines(DE_miR_file)
df <- read.table(TPM, sep = "\t", header = T, stringsAsFactors = F, 
                 check.names = F, quote = "", row.names = 1)
df <- log2(df + 1)
df <- scale(df)
df <- df[rownames(df) %in% miR, ]
pdf('heatmap.pdf', width = 10, height = 10, onefile = F)
pheatmap(df, border_color = NA, 
         color = colorRampPalette(c("green", "black", "red"))(255), 
         scale = "row", cellwidth = 30
         )
dev.off()
