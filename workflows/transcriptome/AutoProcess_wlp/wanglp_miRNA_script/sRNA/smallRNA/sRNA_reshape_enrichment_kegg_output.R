argv <- commandArgs(TRUE)
kegg_out <- argv[1]
output <- argv[2]
path <- '/home/transcriptome/Work/wanglp/script/script_flzx/sRNA/DEG/ko'
df1 <- read.table(path, sep = '\t', stringsAsFactors = F, header = F)
df2 <- read.table(kegg_out, sep = '\t', stringsAsFactors = F, header = F)
df <- data.frame(Category = df1[,1], Pathway = df1[,2], 
                 Genome = df2[,2], Target_gene = df2[,3], 
                 P_value = df2[,4], '-log10(P_value)' = -log10(df2[,4]),
                 check.names = F)
write.table(df, output, sep = '\t', quote = F, row.names = F)
