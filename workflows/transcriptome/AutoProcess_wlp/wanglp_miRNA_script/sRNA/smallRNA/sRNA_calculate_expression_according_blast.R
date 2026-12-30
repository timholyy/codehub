library(hash)
f1 <- function(x){
	length(unique(x))
}
argv <- commandArgs(TRUE)
config_file <- argv[1]
in_file <- argv[2]
out <- argv[3]


df <- read.table(in_file, header = T, sep = "\t", quote = "", 
                 stringsAsFactors = F, check.names = F)
config <- read.table(config_file, header = F, sep = "\t", quote = "",
                 stringsAsFactors = F)
h <- hash(config[, 4], config[, 1])
df$sample <- vapply(df$seqID, function(x) h[[strsplit(x, split = "_")[[1]][1]]], character(1))
miRNA <- tapply(df$mature_miRNA_ID, df$sample, f1)
unique <- tapply(df$seqID, df$sample, length)
total <- tapply(df$count, df$sample, sum)
summ <- data.frame(sample = names(miRNA), miRNA, unique, total)

result <- tapply(df$count, list(df$mature_miRNA_ID, df$sample), sum)
result <- ifelse(is.na(result), 0, result)
result <- as.data.frame(result)
result <- cbind(ID = rownames(result), result)

write.table(summ, paste0(out, '/miRNA.summary') , sep = "\t", quote = F, row.names = F)
write.table(result, paste0(out,"/expression_tmp"), sep = "\t", quote = F, row.names = F)
write.table(result, paste0(out,"/expression"), sep = "\t", quote = F, row.names = F)
write(rownames(result), paste0(out,'/expressed_miR'), sep = '\n')
