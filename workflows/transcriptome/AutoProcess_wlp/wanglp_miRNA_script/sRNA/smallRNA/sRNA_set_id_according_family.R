library(hash)
argv <- commandArgs(TRUE)
in_file <- argv[1]
pre <- argv[2]
out_dir="."
if(length(argv)==3){
	out_dir=argv[3]
}
df <- read.table(in_file, sep = '\t', header = T, check.names = F, stringsAsFactors = F)
colnames(df)[3] <- 'rep miRNA id'
df <- df[order(df[,1]),]
h <- hash(df$Family, 1)
f <- function(family){
    result <- paste(pre, family, h[[family]], sep = '-')
    h[family] <<- h[[family]] + 1
    result
}
id <- vapply(df$Family, f, character(1))
df <- cbind(id, df)
colnames(df)[1] <- "ID"
write.table(df, paste(out_dir,'/expression.xls',sep=""), sep = '\t', row.names = F, quote = F)

