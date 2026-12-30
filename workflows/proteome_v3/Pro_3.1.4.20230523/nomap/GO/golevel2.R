library(ggplot2)
library(TeachingDemos)    
data <- read.table("GOLevel2.txt",sep="\t",header=TRUE)
data <- data[order(data$Seqs),]        
data$Type <- factor(data$Type, levels = c("biological_process", "molecular_function", "cellular_component"))
data$Term <- factor(data$Term,levels = unique(data$Term))
png(filename = "GOLevel2.png",width = 18,height = 20,units = "cm",res = 300)          #高度19
pdf(file = "GOLevel2.pdf", width = 8, height = 10)
p <- ggplot(data = data,aes(x=Term,y=Seqs,fill=Type)) + geom_bar(stat = "identity", width = 0.6) +
  scale_fill_manual(values = c("#473C8B","#EE4000","#FFA500")) +
  labs(y = "Number of Proteins", x = "GO Terms name") +
  ylim(0, max(data$Seqs)*1.1) +
  coord_flip() +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.text.x = element_text(size = 10),
        axis.title.x=element_text(size = 14,margin = margin(c(15,0,0,0))),
        axis.title.y=element_text(size = 14, margin = margin(c(0,20,0,0))),
        plot.margin = unit(c(2.5,1,1.5,1.5),"lines"),
        legend.position = "none")+
  geom_text(aes(label = Seqs, vjust = 0.4, hjust = -0.3), size=3)+
  facet_grid(rows = vars(Type), scales = "free", space = "free")
p
dev.off()
p
dev.off()
