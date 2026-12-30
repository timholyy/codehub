library(ggplot2,lib.loc="/home/transcriptome/Work/Shenl/bin/R.lib/")
prefix <- ''
argv <- commandArgs(TRUE)
in_file <- argv[1]
if(length(argv) > 1){
    prefix <- paste0(argv[2], '_')
}
df <- read.table(in_file, sep = "\t", header = T, 
                 stringsAsFactors = F, check.names = F)
df$Category <- factor(df$Category, levels = unique(df$Category))
df$Pathway <- factor(df$Pathway, levels = rev(df$Pathway))
q <- ggplot(data = df) +
    geom_segment(aes(x = -log10(P_value), y = Pathway, xend = 0, yend = Pathway, 
                     color = Category),
                 size = 2.5) +
    geom_vline(x = -log10(0.05), color = "red", 
               alpha = 0.3, size = 0.1, linetype = "dashed") +
    facet_grid(Category ~ ., scale = "free", space = "free") + 
    theme(legend.position = 'none', strip.text.y = element_text(angle = 0)) +
    xlab("-Log10(P-value)") + ylab("KEGG Pathway")
ggsave(paste0(prefix, "kegg_enrichment.pdf"), width = 10, height = 8)
