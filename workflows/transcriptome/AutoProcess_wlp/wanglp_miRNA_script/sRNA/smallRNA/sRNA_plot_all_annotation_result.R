library(ggplot2)
library(hash)
argv <- commandArgs(TRUE)
config_file <- argv[1]
all_anno <- argv[2]
outdir="."
if(length(argv)==3){
	out_dir=argv[3]
}
map <- read.table(config_file, sep = "\t", header = F,
                  stringsAsFactors = F)
h <- hash(map[,4], map[,1])
df <- read.table(all_anno, sep = '\t', header = T, 
                 stringsAsFactors = F, check.names = F)
df <- df[, c(1, ncol(df))]
df$sample <- vapply(df$ID, function(x) h[[strsplit(x, split = '_')[[1]][1]]], character(1))
df$count <- vapply(df$ID, function(x) as.numeric(strsplit(x, split = 'x')[[1]][2]), numeric(1))
q <- ggplot(data = df, aes(x = sample, fill = conclusion, weight = count)) + 
    geom_bar(position = 'fill', width = 0.7) + 
    scale_fill_brewer(palette = "Set2") + 
    theme_bw() +
    theme(axis.text.x = element_text(angle=90),legend.title = element_blank(), panel.border = element_blank(), panel.grid.major.x = element_blank()) +
    ylab('percentage')
ggsave(paste(out_dir,'/composition_total.pdf',sep=""))

q <- ggplot(data = df, aes(x = sample, fill = conclusion)) + 
    geom_bar(position = 'fill', width = 0.7) + 
    scale_fill_brewer(palette = "Set2") + 
    theme_bw() +
    theme(axis.text.x = element_text(angle=90),legend.title = element_blank(), panel.border = element_blank(), panel.grid.major.x = element_blank()) +
    ylab('percentage')
ggsave(paste(out_dir,'/composition_unique.pdf',sep=""))


