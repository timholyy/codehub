#!/public/opt/bin/R-3.2.0/bin/Rscript
library(ggplot2)
library(dplyr)
library(grid)
library(scales)
argv <- commandArgs(TRUE)
if (length(argv) > 0){
    if (length(argv) == 2){
        in_file <- argv[1]
        sample_id <- argv[2] 
    } else{
        stop("input file and sample id")
    }
}
draw <- read.table(in_file, sep = "\t", header = T)
colnames(draw) <- c("len", "total", "unique")
draw <- draw[draw$len <= 36,]
qt <- ggplot(data = draw, aes(x = factor(len), y = total)) +
    geom_bar(stat = "identity", width = 0.3, fill = "#56B4E9") +
    scale_y_continuous(labels = scientific) +
    labs(x = "Length", y = "total reads", title = "Length Distribution") +
    theme(axis.text.x = element_text(size = 8)) +
    theme(axis.ticks = element_line(size = 0.1)) +
    theme(panel.grid.major = element_line(size = 0.3)) #+
    #scale_y_continuous(label = comma)
qu <- ggplot(data = draw, aes(x = factor(len), y = unique)) +
    geom_bar(stat = "identity", width = 0.3, fill = "#56B4E9") +
    labs(y = "unique reads", x = NULL) +
    scale_y_continuous(labels = scientific) +
    theme(axis.text.y = element_text(size = 7),
          axis.text.x = element_text(size = 5),
          axis.title.y = element_text(size = 8),
          axis.ticks = element_line(size = 0.1),
          panel.grid.major = element_line(size = 0.1),
          panel.grid.minor = element_line(size = 0.05)
          )
    #theme_bw() #+
    #theme(plot.margin = unit(rep(0, 4), "lines"))
pdf(paste(sample_id, "_length_distribution.pdf", sep = ""), width = 7, height = 5)
vpt <- viewport()
vpu <- viewport(x = 0.75, y = 0.7, width = 0.4, height = 0.4)
qt
print(qu, vp = vpu)
dev.off()

png(paste(sample_id, "_length_distribution.png", sep = ""), width = 7, height = 5)
vpt <- viewport()
vpu <- viewport(x = 0.75, y = 0.7, width = 0.4, height = 0.4)
qt
print(qu, vp = vpu)
dev.off()

#ggsave("distribution.pdf", width = 7, height = 5)
