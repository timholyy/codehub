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
#argv=c("/data/working/R04/work/Tnj201811026/TPL201812296//04_miRBase/miRNAs_expressed_all_samples_known.csv","/data/working/R04/work/Tnj201811026/TPL201812296//design/config",".")
in_file <- argv[1]
out_dir=argv[3]
change_id <- FALSE
if(length(argv) > 1){
    config_file = argv[2]
    config <- read.table(config_file, header = F, sep = "\t", stringsAsFactors = F,
                         quote = "")
    h <- hash(config[[4]], config[[1]])
    h=unlist(as.list(h))

    change_id <- TRUE
}

df <- read.table(in_file, header = T, sep = "\t", stringsAsFactors = F,
                 comment.char = "@", quote = "", check.names = F)
df <- df[df$total != 0,]
write.table(unique(df[,3, drop = F]), paste(out_dir,"/expressed_pre",sep=""), col.names = F, row.names = F, quote = F)
write.table(unique(df[,1, drop = F]), paste(out_dir,"/expressed_miR",sep=""), col.names = F, row.names = F, quote = F)

df_uniq <- df[match(unique(df[,1]), df[,1]),]
sample_count=(dim(df_uniq)[2]-4)/2
df_ReadCount=df_uniq[,c(1,(1:sample_count)+4)]
colnames(df_ReadCount)=c("#miRNA",h[colnames(df_ReadCount)[-1]])

df_CPM=df_uniq[,c(1,(1:sample_count)+sample_count+4)]
colnames(df_ReadCount)[1]="ID"
colnames(df_CPM)=colnames(df_ReadCount)

write.table(df_ReadCount, paste(out_dir,"/expression",sep=""), sep = "\t", row.names = F, quote = F)
write.table(df_CPM, paste(out_dir,"/CPM.txt",sep=""), sep = "\t", row.names = F, quote = F)

