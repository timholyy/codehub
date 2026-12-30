#!/usr/lib/R/bin/Rscript
argv <- commandArgs(TRUE)
#in_file <- "RPKM.F0_vs_F7.DESeq.DE_results"
in_file <- argv[1]
temp <- strsplit(in_file, split = '\\.')[[1]]
vs <- temp[length(temp) - 2]
sid <- strsplit(vs, split = '_vs_')[[1]]
pre <- paste0(vs, "_")
if(length(argv) == 2){
    pre = paste(argv[2], "_", sep = "")
}
pvalue=0.05
logFC=1
if(length(argv)>2){
	pvalue=argv[3]
	logFC=argv[4]
}
print(pvalue)
print(logFC)
df <- read.table(in_file, sep = "\t", 
                 stringsAsFactors = F, quote = "", header = T)
df <- df[complete.cases(df[,(ncol(df) - 1)]),]
id <- df[,1]
df <- df[,c((ncol(df) - 2), (ncol(df) - 1))]
f_all <- function(x){
    ifelse((((x[1] > logFC) || (x[1] < ((-1) * logFC))) && (x[2] < pvalue)), T, F)
}
f_down <- function(x){
    ifelse((((x[1] < ((-1)*logFC))) && (x[2] < pvalue)), T, F)
}
f_up <- function(x){
    ifelse((((x[1] > logFC)) && (x[2] <= pvalue)), T, F)
}
DE_id <- id[apply(df, 1, f_all)]
down <- sum(apply(df, 1, f_down), na.rm = T)
up <- sum(apply(df, 1, f_up), na.rm = T)
DE <- sum(apply(df, 1, f_all), na.rm = T)
all <- nrow(df)
result <- c(up, round(up / all * 100, 2),
            down, round(down / all * 100, 2),
            DE, round(DE / all * 100, 2))
result <- as.character(result)
percentage <- c(2, 4, 6)
result[percentage] <- paste(result[percentage], "%", sep = "")


cat(sid[2]); cat("\t"); cat(sid[1]); cat("\t"); cat(result, sep = "\t"); cat("\n")
cat(DE_id, file = paste(pre, "DE_miR_id.txt", sep = ""), sep = "\n")
