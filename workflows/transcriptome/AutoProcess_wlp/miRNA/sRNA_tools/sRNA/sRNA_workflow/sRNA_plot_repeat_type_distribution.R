#!/public/opt/bin/R-3.2.0/bin/Rscript
library(ggplot2)
argv <- commandArgs(TRUE)
in_file <- argv[1]
sample <- argv[2]
df <- read.table(in_file, header = F, sep = "\t", quote = "", 
                 stringsAsFactors =F)
qplot(data = df, x = V1, y = V2, geom = "bar", stat = "identity", fill = I("#56B4E9")) + 
xlab("Repeat Type") + 
ylab("Reads") +
coord_flip()
name <- paste(sample, "_repeat_type.pdf", sep = "")
ggsave(name)
ggsave(paste(sample, "_repeat_type.png", sep = ""))
