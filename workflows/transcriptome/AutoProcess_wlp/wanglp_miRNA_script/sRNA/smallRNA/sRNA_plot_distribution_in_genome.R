#!/public/opt/bin/R-3.2.0/bin/Rscript
library(ggplot2)
argv <- commandArgs(TRUE)
in_file <- argv[1]
sample_id <- argv[2]
chr_order <- argv[3]
out_dir=argv[4]
pdf1=paste(out_dir,"/",sample_id, "_distribution_in_genome_unique.pdf",sep="")
pdf2=paste(out_dir,"/",sample_id, "_distribution_in_genome_total.pdf",sep="")

connect <- file(in_file, "r")
result_unique <- vector()
result_total <- vector()
while(TRUE){
    line <- readLines(connect, n = 1)
    if (length(line) == 0) break
    ve <- strsplit(line, "\t")[[1]]
    count <- as.numeric(strsplit(ve[1], "x")[[1]][2])
    id <- paste(ve[6], ve[11], sep = "@")
    if (id %in% names(result_unique)){
        result_unique[[id]] <- result_unique[[id]] + 1
        result_total[[id]] <- result_total[[id]] + count
    } else {
        result_unique[id] <- 1
        result_total[id] <- count
    }
}
result_unique <- result_unique[which(nchar(names(result_unique)) < 7)]
result_total <- result_total[which(nchar(names(result_total)) < 7)]
draw_unique <- data.frame(result_unique)
draw_total <- data.frame(result_total)
draw_unique$chrom <- sapply(rownames(draw_unique), function(x) strsplit(x, "@")[[1]][1])
draw_total$chrom <- sapply(rownames(draw_total), function(x) strsplit(x, "@")[[1]][1])
draw_unique$zhengfu <- sapply(rownames(draw_unique), function(x) strsplit(x, "@")[[1]][2])
draw_total$zhengfu <- sapply(rownames(draw_total), function(x) strsplit(x, "@")[[1]][2])
for (i in 1:nrow(draw_unique)) {
    if (draw_unique[i,3] == "-"){
        draw_unique[i,1] <- 0 - draw_unique[i,1]
    }
}
for (i in 1:nrow(draw_total)) {
    if (draw_total[i,3] == "-"){
        draw_total[i,1] <- 0 - draw_total[i,1]
    }
}
cc <- file(chr_order, "r")
orderlist <- readLines(cc)
draw_unique <- transform(draw_unique, chrom = factor(chrom, levels = orderlist))
draw_total <- transform(draw_total, chrom = factor(chrom, levels = orderlist))

ggplot(data=draw_unique, aes(x=chrom, y=result_unique,fill = zhengfu)) +
    geom_bar(stat="identity", position = "dodge", width = 0.5)+
#qplot(chrom, result_unique, data = draw_unique, geom = "histogram", stat = "identity",
#      fill = zhengfu, position = "dodge", width = 0.5) +
    theme(legend.title = element_blank(),panel.grid.major = element_line(size = 0.1), panel.grid.minor = element_line(size = 0.05),axis.ticks = element_line(size = 0.1)) +
    labs(x = "chromosome", y = "unique reads", title = "Distribution in Genome")
ggsave(pdf1, width = 8, height = 5)
ggplot(data=draw_total, aes(x=chrom, y=result_unique,fill = zhengfu)) +
geom_bar(stat="identity", position = "dodge", width = 0.5)+
#qplot(chrom, result_total, data = draw_total, geom = "histogram", stat = "identity",
#      fill = zhengfu, position = "dodge", width = 0.5) +
    theme(legend.title = element_blank(),panel.grid.major = element_line(size = 0.1), panel.grid.minor = element_line(size = 0.05),axis.ticks = element_line(size = 0.1)) +
    labs(x = "chromosome", y = "total reads", title = "Distribution in Genome")
ggsave(pdf2, width = 8, height = 5)
