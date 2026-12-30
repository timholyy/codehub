suppressMessages(library(openxlsx))
suppressMessages(library(dplyr))

args <- commandArgs(T)
annot <- as.character(args[1])
# annot <- "../D_vs_C/P20180600406.annot"
query2map <- as.character(args[2])
# query2map <- "../D_vs_C/kegg/query2map.txt"
infile <- as.character(args[3])
# infile <- "../D_vs_C/1.txt"
infor <- as.character(args[4])
# infor <- "protein.info"

infile_df <- read.table(file = infile, sep = "\t", header = T, stringsAsFactors = F, quote = "", check.names = F, comment.char = "")
names(infile_df)[1] <- c("proid")

#if (ncol(infile_df) > 3){
 # infile_df <- infile_df[, -2]
#}
#### REPORT ####
go_df <- read.table(file = annot, sep = "\t", header = F, stringsAsFactors = F, quote = "") %>%
  filter(V1 %in% infile_df$proid)
go_df <- go_df[complete.cases(go_df), ]
names(go_df)[1] <- "proid"

go_df2 <- plyr::ddply(go_df, "proid", function(x){
  tmp <- arrange(x, V4)
  paste(c(paste0(tmp$V2, "(", tmp$V4, ":", tmp$V3, ")")), collapse = ";")
})

kegg_df <- read.table(file = query2map, sep = "\t", header = T, stringsAsFactors = F, quote = "", fill = T) %>%
  select(c(1,5,6)) %>%
  filter(! Map_ID == "") %>%
  unique()
names(kegg_df)[1] <- "proid"

kegg_df2 <- plyr::ddply(kegg_df, "proid", function(x){
  tmp <- x
  paste(c(paste0(tmp$Map_ID, "(", tmp$Map_Name, ")")), collapse = ";")
})

if (!is.na(infor)){
  infor_df <- read.table(file = infor, sep = "\t", header = T, stringsAsFactors = F, quote = "", fill = T)
  names(infor_df)[1] <- "proid"
  res <- left_join(infile_df, infor_df, by = "proid")
  res <- left_join(res, go_df2, by = "proid")
  res <- left_join(res, kegg_df2, by = "proid")
  res[is.na(res)] <- "-"
  res[res == ""] <- "-"
  names(res)[c(1,ncol(res)-1,ncol(res))] <- c("Protein IDs", "GO annotations", "Pathways")
  
  write.table(res, file = "Annotation.xls", sep = "\t", col.names = T, row.names = F, quote = F)
  
}else{
  res <- left_join(infile_df, go_df2, by = "proid")
  res <- left_join(res, kegg_df2, by = "proid")
  res[is.na(res)] <- "-"
  res[res == ""] <- "-"
  names(res)[c(1,ncol(res)-1,ncol(res))] <- c("Protein IDs", "GO annotations", "Pathways")
  
  write.table(res, file = "Annotation.xls", sep = "\t", col.names = T, row.names = F, quote = F)
}
