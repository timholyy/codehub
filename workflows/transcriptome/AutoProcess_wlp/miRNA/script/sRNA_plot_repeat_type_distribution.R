#!/public/opt/bin/R-3.2.0/bin/Rscript
library(ggplot2)
argv <- commandArgs(TRUE)
in_file=argv[1]
sample=argv[2]
#in_file <- "/home/R05/bin/miRNA/201901/07_repeat/A11_repeat_type_unique.summary"
#sample <- "/home/R05/bin/miRNA/201901/07_repeat/A11_unique"
pdf <- paste(sample, "_repeat_type.pdf", sep = "")
png <- paste(sample, "_repeat_type.png", sep = "")


df <- read.table(in_file, header = F, sep = "\t", quote = "", 
                 stringsAsFactors =F)
colnames(df)=c("Type","Count")
q=ggplot(data = df, aes(x=factor(Type), y=Count)) +
    geom_bar(stat="identity", width = 0.7,fill =  "#56B4E9")+
    scale_fill_brewer(palette = "Pastel2") +
    labs(x = "Repeat Type", y = "Reads", title = "") +
    coord_flip()+
    theme_bw() +
    theme(legend.title = element_blank(), panel.border = element_blank(), #panel.grid.major.x = element_blank(),panel.grid.minor.x = element_blank(),
    #panel.grid.major.y = element_blank(),panel.grid.minor.y = element_blank()
    )
ggsave(png)
ggsave(pdf)


#qplot(data = df, x = V1, y = V2, geom = "bar", stat = "identity", fill = I("#56B4E9")) + 
#xlab("Repeat Type") + 
#ylab("Reads") +
#coord_flip()
#name <- paste(sample, "_repeat_type.pdf", sep = "")
#ggsave(name)

