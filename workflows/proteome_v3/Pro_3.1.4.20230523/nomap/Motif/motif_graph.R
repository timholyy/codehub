arg <- commandArgs(T)
path <- arg[1]
filename <- arg[2]
motif_fold <- arg[3] 
#print(path)
#print(filename)

setwd(path)
library(ggplot2)

png(filename = "motif_count.png",width = 22,height = 20,units = "cm",res=600)
pdf(file="motif_count.pdf",width=10,height=8)

data <- read.table(file = filename, sep = "\t", header = FALSE, stringsAsFactors = F)
colnames(data) <- c("name", "count")
data <- data.frame(data,type = rep("Motif Numbers Analysis",nrow(data)),stringsAsFactors = F)
data <- head(data[order(-data$count),],20)
data$name <- factor(data$name,levels = data$name[nrow(data):1])
motif_num <- nrow(data)
p <- ggplot(data, aes(x = name, y = count)) +
  geom_bar(stat = "identity", fill = "#473C8B", width = 0.7) +
  labs(y = "The number of Peptides") +
  theme_bw() +
  coord_flip() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.line.x = element_line(size = 0.5),
    axis.line.y = element_line(size = 0.5),
    axis.text.x = element_text(size = 10, vjust = 0,hjust = 1),
    axis.title.x=element_text(size = 13,vjust = -1),
    strip.text = element_text(size = 12),
    axis.title.y=element_blank(),
    plot.margin = unit(c(1.5,2,1.5,2),"lines"),
  ) +
  scale_y_continuous(expand = c(0, 0),limits = c(0,max(data$count)*1.1)) +
  geom_text(aes(label = data$count, vjust = 0.4, hjust = -0.3),size=3) +
  facet_grid(cols = vars(type), scales = "free", space = "free")
p
dev.off()
p
dev.off()

#######################################################################################################

png(filename = "motif_fold.png",width = 22,height = 20,units = "cm",res=600)
pdf(file="motif_fold.pdf",width=10,height=8)

data_fold <- read.table(file = motif_fold, sep = "\t", header = FALSE, stringsAsFactors = F)
colnames(data_fold)[c(2,4)] <- c("name", "fold")
data_fold <- head(data_fold[order(data_fold$fold, decreasing = T),],20)
data_fold$name <- factor(data_fold$name, levels = data_fold$name[nrow(data_fold):1])
data_fold$type <- rep("Motif Enrichment", nrow(data_fold))
p2 <- ggplot(data_fold, aes(x = name, y = fold)) +
  geom_bar(stat = "identity", fill = "#473C8B", width = 0.7) +
  labs(y = "Fold increase") +
  coord_flip() +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.line.x = element_line(size = 0.5),
    axis.line.y = element_line(size = 0.5),
    axis.text.y = element_text(face = "bold"),
    axis.text.x = element_text(size = 11),
    axis.title.y=element_blank(),
    axis.title.x=element_text(size = 14,margin = margin(c(15,0,0,0))),
    strip.text = element_text(size = 12),
    plot.margin = unit(c(1.5,2,1,1.5),"lines")
  ) +
  scale_y_continuous(expand = c(0, 0),limits = c(0,max(data_fold$fold)*1.1))+
  facet_grid(cols = vars(type), scales = "free", space = "free")
p2
dev.off()
p2
dev.off()