#!/usr/lib/R/bin/Rscript
library(hash)

change <-function(id){
    if(change_id){
        h[[id]]
    }else{
        id
    }
}
argv <- commandArgs(TRUE)
in_file <- argv[1]
out_dir=argv[3]
change_id <- FALSE
if(length(argv) > 1){
    config_file = argv[2]
    config <- read.table(config_file, header = F, sep = "\t", stringsAsFactors = F,
                         quote = "")
    h <- hash(config[[4]], config[[1]])
    change_id <- TRUE
}

df <- read.table(in_file, header = T, sep = "\t", stringsAsFactors = F,
                 comment.char = "@", quote = "", check.names = F)
df <- df[df$total != 0,]
write.table(unique(df[,3, drop = F]), paste(out_dir,"/expressed_pre",sep=""), col.names = F, row.names = F, quote = F)
df <- df[,c(-2, -3, -4)]
x <- (1:((ncol(df) - 1) / 2)) + 1
x <- c(1, x)
df <- df[, x]
df <- df[match(unique(df[,1]), df[,1]),]
colnames(df)[1] = "ID"
colnames(df)[2:ncol(df)] <- sapply(colnames(df)[2:ncol(df)], change)
write.table(df, paste(out_dir,"/expression",sep=""), sep = "\t", row.names = F, quote = F)
write.table(df[,1, drop = F], paste(out_dir,"/expressed_miR",sep=""), col.names = F, row.names = F, quote = F)
