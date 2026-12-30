library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_file1 <- commandArgs(TRUE)[2]

df <- read.table(in_file, sep = "\t", header = T, 
                 stringsAsFactors = F, check.names = F)
colnames(df)=c("Category", "Pathway", "Number")
df$Category <- factor(df$Category, levels = unique(df$Category))
df$Pathway <- factor(df$Pathway, levels = rev(df$Pathway))
q <- ggplot(data = df) +
    geom_segment(aes(x = Number, y = Pathway, xend = 0, yend = Pathway, 
                     color = Category),
                 size = 2.5) +
#    geom_vline(x = -log10(0.05), color = "red", 
#               alpha = 0.3, size = 0.1, linetype = "dashed") +
    facet_grid(Category ~ ., scale = "free", space = "free") +
    theme(legend.position = 'none', strip.text.y = element_text(angle = 0)) +
    xlab("Number") + ylab("KEGG Pathway")
ggsave(out_file1, width = 10, height = 8)
ggsave(paste(out_file1,"png",sep="."), width = 10, height = 8)

