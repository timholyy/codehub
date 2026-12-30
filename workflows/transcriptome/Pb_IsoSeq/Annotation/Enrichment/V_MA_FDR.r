library(ggplot2)
#library(ggplot2,lib.loc="/home/transcriptome/Work/Shenl/bin/R.lib")
argv <- commandArgs(TRUE)
in_file <- argv[1]
Volcano_file <- argv[2]
MA_file <- argv[3]
foldchange<-1
FDR<-0.05
foldchange<-as.numeric(argv[4])
FDR<-as.numeric(argv[5])
df <- read.table(in_file, sep = "\t", 
                 stringsAsFactors = F, quote = "", header = T)
miR <- df[,1]
df <- df[, -1]
f <- function(x){
    ifelse((((x[5] > foldchange) || (x[5] < -foldchange)) && (x[7] < FDR)), "DE mRNA", "No Diff")
}
df$threshold <- apply(df, 1, f)
q <- ggplot(df, aes(log2FoldChange, -log10(padj), color = threshold)) +
    geom_point(alpha=0.7, size=1) +
    #xlim(c(-10, 10)) + 
    #ylim(c(0, 10)) +
    xlab("log2(Fold Change)") + ylab("-log10(FDR)") +
    geom_vline(xintercept = foldchange, alpha = .25,linetype="dashed", size = 0.25) +
    geom_vline(xintercept = -foldchange, alpha = .25,linetype="dashed", size = 0.25) +
    geom_hline(yintercept = -log10(pvalue), alpha = .25,linetype="dashed", size = 0.25)+
    theme(legend.title = element_blank())
ggsave(Volcano_file, width = 7, height = 5.8)
ggsave(paste(Volcano_file,"png",sep="."))

df$log2AverageIntensity <- 0.5 * log2(df$baseMeanA * df$baseMeanB)
q <- ggplot(df, aes(log2AverageIntensity, log2FoldChange, color = threshold)) +
    geom_point(alpha=0.7, size=1) +
    #ylim(c(-10, 10)) + 
    #ylim(c(0, 10)) +
    xlab("A") + ylab("M") +
    #geom_vline(x = 1, size = 0.05, alpha = .5) +
    #geom_vline(x = -1, size = 0.05, alpha = .5) +
    #geom_hline(y = -log10(0.05), size = 0.05, alpha = .5) +
    theme(legend.title = element_blank())
ggsave(MA_file, width = 7, height = 5)
ggsave(paste(MA_file,"png",sep="."))

