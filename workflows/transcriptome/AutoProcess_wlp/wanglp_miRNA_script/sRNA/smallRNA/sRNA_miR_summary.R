#!/public/opt/bin/R-3.2.0/bin/Rscript
library(hash)
f1 <- function(x){
    x <- h[[x]]
    miRNA <- length(unique(csv[csv[,colnames(csv)==x] > 0, ][,1]))
    pre <- length(unique(csv[csv[,colnames(csv)==x] > 0, ][,3]))
    unique_reads <- sum(df$id == x)
    total_reads <- sum(df$count[df$id == x])
    c(miRNA = miRNA, precursor = pre, 
      unique_reads = unique_reads, total_reads = total_reads)
}

f2 <- function(x){
    count <- strsplit(x, split = "_x")[[1]][2]
    id <- strsplit(x, split = "_")[[1]][1]
    c(id = id , count = count)
}

f3 <- function(x){
    strsplit(x, split = ".", fixed = T)[[1]][1]
}

argv <- commandArgs(TRUE)
config_file <- argv[1]
csv_file <- argv[2]
arf_file <- argv[3]
out_dir=argv[4]
map <- read.table(config_file, sep = "\t", header = F,
                  stringsAsFactors = F)
h <- hash(map[,1], map[,4])
csv <- read.table(csv_file, sep = "\t", header = T, comment.char = "@",
                  stringsAsFactors = F, check.names = F)
arf <- read.table(arf_file, sep = "\t", header = F, stringsAsFactors = F)
v <- unique(arf[,1])
df <- sapply(v, f2)
df <- t(df)
df <- data.frame(id = df[,1], count = as.numeric(df[,2]), stringsAsFactors = F)
result <- t(sapply(map[,1], f1))
result <- cbind(rownames(result), result)
colnames(result)[1] <- "sample"
write.table(result,paste(out_dir, "/miR_annotation.summary",sep=""), sep = "\t", quote = F, row.names = F)
