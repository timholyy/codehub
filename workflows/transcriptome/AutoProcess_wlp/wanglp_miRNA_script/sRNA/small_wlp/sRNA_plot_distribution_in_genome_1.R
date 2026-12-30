#!/public/opt/bin/R-3.2.0/bin/Rscript
library(ggplot2)
library(hash)

argv <- commandArgs(TRUE)
config_file<-argv[1]
in_file <- argv[2]
chr_order <- argv[3]
outdir="."
if(length(argv)==4){outdir=argv[4]}

map <- read.table(config_file, sep = "\t", header = F,
                  stringsAsFactors = F)
h <- hash(map[,4], map[,1])

df <- read.table(in_file,header=T,quote="")

orderlist<-c()
if(length(argv)>2){
	cc <- file(chr_order, "r")
	orderlist <- readLines(cc)
}
sample <- unique(as.vector(df$ID))
print(sample)
for( n in sample ){

	draw_data=df[df$ID == n,]
	if(length(orderlist)>0){
		draw_data <- transform(draw_data, chr = factor(chr, levels = orderlist))
	}else{
		sub_row = 40;
		if(nrow(draw_data) < 40){sub_row=nrow(draw_data)}
		draw_data <- draw_data[1:sub_row,]
	}
	draw_data$sample =h[[n]]

	ggplot(draw_data)+
		geom_col(aes(chr,uniq,fill=strand),position="dodge")+
		theme(legend.title = element_blank(),panel.grid.major = element_line(size = 0.1), panel.grid.minor = element_line(size = 0.05),axis.ticks = element_line(size = 0.1),axis.text.x=element_text(size=8,angle=90)) +
		labs(x = "chromosome", y = "unique reads", title = "Distribution in Genome")
	ggsave(paste(outdir,"/",h[[n]], "_distribution_in_genome_unique.pdf", sep = ""), width = 8, height = 5)
	ggsave(paste(outdir,"/",h[[n]], "_distribution_in_genome_unique.png", sep = ""), width = 8, height = 5)

	ggplot(draw_data)+
		geom_col(aes(chr,total,fill=strand),position="dodge")+
		theme(legend.title = element_blank(),panel.grid.major = element_line(size = 0.1), panel.grid.minor = element_line(size = 0.05),axis.ticks = element_line(size = 0.1),axis.text.x=element_text(size=8,angle=90)) +
		labs(x = "chromosome", y = "total reads", title = "Distribution in Genome")
	ggsave(paste(outdir,"/",h[[n]], "_distribution_in_genome_total.pdf", sep = ""), width = 8, height = 5)	
	ggsave(paste(outdir,"/",h[[n]], "_distribution_in_genome_total.png", sep = ""), width = 8, height = 5)	
	
	
#	qplot(chr, uniq, data = draw_data, geom = "histogram", stat = "identity",
#	      fill = strand, position = "dodge", width = 0.5) +
#	    theme(legend.title = element_blank(),panel.grid.major = element_line(size = 0.1), panel.grid.minor = element_line(size = 0.05),axis.ticks = element_line(size = 0.1),axis.text.x=element_text(size=8,angle=90)) +
#	    labs(x = "chromosome", y = "unique reads", title = "Distribution in Genome")
#	qplot(chr, total, data = draw_data, geom = "histogram", stat = "identity",
#	      fill = strand, position = "dodge", width = 0.5) +
#	    theme(legend.title = element_blank(),panel.grid.major = element_line(size = 0.1), panel.grid.minor = element_line(size = 0.05),axis.ticks = element_line(size = 0.1),axis.text.x=element_text(size=8,angle=90)) +
#	    labs(x = "chromosome", y = "total reads", title = "Distribution in Genome")
#	ggsave(paste(h[[n]], "_distribution_in_genome_total.pdf", sep = ""), width = 8, height = 5)

}


