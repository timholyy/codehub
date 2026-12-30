args <- commandArgs(T)
protein2loc_dir <- as.character(args[1])
dif_list_dir <- as.character(args[2])
result_dir <- as.character(args[3])
protein2loc <- read.table(protein2loc_dir,header = T,sep="\t",stringsAsFactors = F,check.names = F)
dif_list <- read.table(dif_list_dir,header = F,sep="\t",stringsAsFactors = F)[,1]
result <- protein2loc[apply(protein2loc, 1, function(x){return(x[1] %in% dif_list)}),]
write.table(result,result_dir,col.names = T,row.names = F,sep = "\t",quote = F)
