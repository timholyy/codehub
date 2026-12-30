argv <- commandArgs(TRUE)
go_out <- argv[1]
type <- argv[2]
output <- argv[3]
path <- paste0('/home/transcriptome/Work/wanglp/script/script_flzx/sRNA/DEG/',type)
df1 <- read.table(path, sep = '\t', stringsAsFactors = F, header = F)
df2 <- read.table(go_out, sep = '\t', stringsAsFactors = F, header = F)
df <- data.frame(GOSlim = df2[,1], Category = df1[,1], Description = df1[,2], 
                 Target_gene_count = df2[,2], Genome = df2[,4], 
                 P_value = df2[,6], '-log10(P_value)' = -log10(df2[,6]), Target_gene_id = df2[,10],
                 check.names = F)
write.table(df, output, sep = '\t', quote = F, row.names = F)
