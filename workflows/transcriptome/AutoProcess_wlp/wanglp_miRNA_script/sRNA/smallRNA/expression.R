library(hash)
library(tibble)
library(data.table)
argv <- commandArgs(TRUE)
in_file <- argv[1]
outdir="."
if(length(argv)==2){
        outdir=argv[2]
}
df <- read.table(in_file, sep = '\t', header = T, check.names = F, stringsAsFactors = F)
df <- rownames_to_column(df,var="tsRNA_id")
df$tsRNA_id= paste("tsRNA",sprintf("%05d",as.numeric(df$tsRNA_id)),sep="-")
write.table(df[,1:2],paste(outdir,"id_mapping.txt",sep="/"),quote=F,row.names = F,sep="\t")
df$ID=NULL
colnames(df)[1] <- "ID"
write.table(df,paste(outdir,"expression",sep="/"),quote=F,row.names = F,sep="\t")

