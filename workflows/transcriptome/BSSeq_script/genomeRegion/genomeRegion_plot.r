library(ggplot2)
library(gridExtra)
library(reshape2)
argv <- commandArgs(TRUE)
infile <- argv[1]
out_dir <-argv[2]
df <-read.table(infile,header=T)

sample <- unique(df$sampleID)

for (x in sample){
  data <- df[df$sampleID == x ,]
  ggplot(data=data,aes(region,weight=percent))+geom_bar(aes(fill=context),position = "dodge")+labs(y="Methylate CX %",x="region")       
  ggsave(paste(out_dir,"/",x,".gene_region_methylation.pdf",sep=""))
}
