argv <- commandArgs(TRUE)
if(length(argv)==0){
	cat("\n\tRscript barplot_ggplot.R <expressed_miR.fa> <directory>\n\n")
	q()
	n
}


library(ggplot2)
library(dplyr)
library(grid)
library(reshape2)
library(scales)
in_file <- argv[1]

out_dir="."
if(length(argv)==2){
	out_dir=argv[2]
}
#in_file="expressed_miR.fa"
#out_dir="."

pdf=paste(out_dir,"/","miRNA_First_Nucleotide_Bias.pdf",sep="")
pdf2=paste(out_dir,"/","miRNA_Nucleotide_Bias_at_Each_Position.pdf",sep="")
png=paste(out_dir,"/","miRNA_First_Nucleotide_Bias.png",sep="")
png2=paste(out_dir,"/","miRNA_Nucleotide_Bias_at_Each_Position.png",sep="")
v <- readLines(in_file);
ma <- matrix(v, byrow = T, ncol = 2)
df <- data.frame(ma, stringsAsFactors = F)
df$len <- sapply(df[,2],nchar)
seqs <- df[,2]
f <- function(x, aucg, position){
    ifelse(substr(x, position, position) == aucg, 1, 0)
}
df$fA <- sapply(df[,2], f, aucg = "A", position = 1)
df$fT <- sapply(df[,2], f, aucg = "T", position = 1)
df$fU1 <- sapply(df[,2], f, aucg = "U", position = 1)
df$fU=df$fT+df$fU1
df$fC <- sapply(df[,2], f, aucg = "C", position = 1)
df$fG <- sapply(df[,2], f, aucg = "G", position = 1)
df <- df[, c(-1, -2)]
df <- df[df$len >= 18,]
by_len <- group_by(df, len)
draw <- summarize(by_len,
                  A = sum(fA),
                  U = sum(fU),
                  C = sum(fC),
                  G = sum(fG)
                    )
me <- melt(draw, id = "len")
ggplot(data=me, aes(x=factor(len), y=value,fill = variable)) +
    geom_bar(stat="identity", position = "fill", width = 0.7)+
    scale_fill_brewer(palette = "Pastel2") +
    labs(x = "length(nt)", y = "", title = "miRNA First Nucleotide Bias") +
    theme_bw() +
    theme(legend.title = element_blank(), panel.border = element_blank(), panel.grid.major.x = element_blank())
ggsave(pdf, width = 7, height = 5)
ggsave(png, width = 7, height = 5)




maxlen <- max(nchar(seqs))
dff <- data.frame(position = c(1:maxlen), A = c(rep(0,maxlen)), U = c(rep(0,maxlen)), C = c(rep(0,maxlen)), G = c(rep(0,maxlen)))
for (i in 1:length(seqs)){
    for (j in 1:nchar(seqs[i])){
        dff$A[j] <- dff$A[j] + f(seqs[i], "A", j)
        dff$U[j] <- dff$U[j] + f(seqs[i], "U", j)
        dff$U[j] <- dff$U[j] + f(seqs[i], "T", j)
        dff$C[j] <- dff$C[j] + f(seqs[i], "C", j)
        dff$G[j] <- dff$G[j] + f(seqs[i], "G", j)
    }
}
me <- melt(dff, id = "position")
ggplot(data=me, aes(x=factor(position), y=value,fill = variable)) +
    geom_bar(stat="identity", position = "fill", width = 0.7)+
    scale_fill_brewer(palette = "Set2") +
    theme_bw() +
    theme(legend.title = element_blank(), panel.border = element_blank(), panel.grid.major.x = element_blank()) +
    labs(x = "Position", y = "", title = "miRNA Nucleotide Bias at Each Position")
ggsave(png2, width = 10, height = 5)
ggsave(pdf2, width = 10, height = 5)

