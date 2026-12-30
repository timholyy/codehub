library(hash)
argv <- commandArgs(TRUE)
config_file <- argv[1]
in_file <- argv[2]
type <- argv[3]
out_dir="."
if(length(argv)==4){
	out_dir=argv[4]
}
map <- read.table(config_file, sep = "\t", header = F,
                  stringsAsFactors = F)
h <- hash(map[,4], map[,1])
df <- read.table(in_file, sep = '\t', 
                 stringsAsFactors = F, check.names = F)
df=df[!duplicated(df[,1]),]
df <- df[, c(1, ncol(df))]
colnames(df) <- c("ID", "anno")
df$sample <- vapply(df$ID, function(x) h[[strsplit(x, split = '_')[[1]][1]]], character(1))
df$count <- vapply(df$ID, function(x) as.numeric(strsplit(x, split = 'x')[[1]][2]), numeric(1))
result <- data.frame(pi_novel = tapply(df$anno, df$sample, function(x) length(unique(x))), 
                     unique = tapply(df$count, df$sample, length), 
                     total = tapply(df$count, df$sample, sum))
result <- cbind(rownames(result), result)
colnames(result)[1] <- 'sample'
colnames(result)[2] <- type
write.table(result, paste0(out_dir,"/",type, '_annotation.summary'), sep = '\t', quote = F, row.names = F)
