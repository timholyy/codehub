argv=commandArgs(TRUE)
cat("\n[Start] /YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA/bin/chromosome.R\n\n")
if(length(argv)==0){
	cat("\nUsage:\n")
	cat(" Rscript /home/R05/script/chromosome.R <CHR.df.txt> <chromosome>\n")
	cat("   <chromosome>:   /home/transcriptome/Database/genome/Ovis_aries/DNA/chromosome.txt\n\n")
	quit()
	n


}

library(ggplot2)
data=read.table(argv[1])
colnames(data)=c("Sample","Chromosome","Count")
chro=read.table(argv[2])
rownames(chro)=chro[,1]
chro[levels(as.factor(data[,2])),"levels"]=levels(as.factor(data[,2]))

chro=subset(chro,!is.na(chro[,2]))
head(data)
data$Chromosome = factor(data$Chromosome, levels=chro[,2])


q <- ggplot(data = data, aes(x = Chromosome, fill = Sample, weight = Count)) +
    geom_bar(position = 'stack', width = 0.7) +
    theme_bw() +
    theme(axis.text.x = element_text(angle=90),legend.title = element_blank(), panel.border = element_blank(), panel.grid.major.x = element_blank()) +
  ylab('Count')+
  xlab('Chromosome')
ggsave('circRNA_chromosome.pdf')
ggsave('circRNA_chromosome.png')

