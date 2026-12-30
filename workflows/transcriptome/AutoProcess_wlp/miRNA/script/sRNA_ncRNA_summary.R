#!/public/opt/bin/R-3.2.0/bin/Rscript
f1 <- function(x){
    f <- function(t){
        reads <- df$old_id[df$id == x & df$type == t]
        reads <- unique(reads)
	if(length(reads)==0){
		c(unique_reads = 0, total_reads = 0)
	}else{
	        total <- sum(sapply(reads, function(xx) as.numeric(strsplit(xx, split = "x")[[1]][2])))
        	c(unique_reads = length(reads), total_reads = total)
	}
    }
    RNA <- c("rRNA", "tRNA", "snRNA", "snoRNA")
    sapply(RNA, f)
}
f2 <- function(x){
    id <- strsplit(x, split = "_")[[1]][1]
    c(id = id, old_id = x)
}

f3 <- function(x){
    if (grepl("gene_biotype=snRNA", x)){return("snRNA")}
    if (grepl("gene_biotype=snoRNA", x)){return("snoRNA")}
    if (grepl("gene_biotype=rRNA", x)){return("rRNA")}
    if (grepl("gene_biotype=tRNA", x)){return("tRNA")}
   if (grepl("snRNA", x)){return("snRNA")}
    if (grepl("snoRNA", x)){return("snoRNA")}
    if (grepl("rRNA", x)){return("rRNA")}
    if (grepl("tRNA", x)){return("tRNA")} 
}

f4 <- function(x){
    strsplit(x, split = ".", fixed = T)[[1]][1]
}
argv <- commandArgs(TRUE)
config_file <- argv[1]
nc_file <- argv[2]
out_dir=argv[3]
map <- read.table(config_file, sep = "\t", header = F,
                  stringsAsFactors = F)
nc <- read.table(nc_file, sep = "\t", header = F, stringsAsFactors = F)
df <- sapply(nc[,1], f2)
df <- t(df)
df <- cbind(df, type = sapply(nc[, ncol(nc)], f3))
rownames(df) <- NULL
df <- as.data.frame(df, stringsAsFactors = F)


result <- t(sapply(map[,4], f1))
rownames(result) <- map[,1]
unique_reads <- result[, c(1,3,5,7)]
total_reads <- result[, c(2,4,6,8)]
colnames(unique_reads) <- c("rRNA", "tRNA", "snRNA", "snoRNA")
colnames(total_reads) <- c("rRNA", "tRNA", "snRNA", "snoRNA")
unique_reads <- cbind(sample = rownames(unique_reads), unique_reads)
total_reads <- cbind(sample = rownames(total_reads), total_reads)
write.table(unique_reads, paste(out_dir,"/ncRNA_summary_unique.txt",sep=""), sep = "\t", quote = F,
            row.names = F)
write.table(total_reads, paste(out_dir,"/ncRNA_summary_total.txt",sep=""), sep = "\t", quote = F,
            row.names = F)
