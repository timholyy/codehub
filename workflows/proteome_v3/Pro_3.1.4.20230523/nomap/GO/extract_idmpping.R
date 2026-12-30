library(dplyr)

args <- commandArgs(T)
prefix <- as.character(args[1])
# prefix <- "xxxx"

idmapping_annot <- list.files(pattern = "*idmapping.annot", ignore.case = T, full.names = T)

data <- read.table(file = idmapping_annot, sep = "\t", header = T, stringsAsFactors = F, quote = "", fill = T)
all_list <- read.table(file = "all_list.txt", sep = "\t", header = F, stringsAsFactors = F)
names(all_list) <- "proid"

novelpro <- filter(all_list, grepl("novel", proid, ignore.case = T))

if (nrow(novelpro) > 0){
  write.table(novelpro, file = "novelprotein_list.txt", sep = "\t", col.names = F, row.names = F, quote = F)
}

###############################################################################################

res <- left_join(all_list, data, by = "proid")
res_go <- unique(res[,c("proid","goid")])
res_go[res_go == ""] <- NA
res_go <- res_go[complete.cases(res_go),]

go_annot_file <- paste0(prefix, "_mapping.annot")
write.table(res_go, file = go_annot_file, sep = "\t", col.names = F, row.names = F, quote = F)

res_kegg <- unique(res[,c("proid","keggid")])
res_kegg <- dplyr::distinct(res_kegg, proid, .keep_all = TRUE)
# res_kegg[res_kegg == ""] <- NA
# res_kegg <- res_kegg[complete.cases(res_kegg),]
write.table(res_kegg, file = "all.ko", sep = "\t", col.names = F, row.names = F, quote = F, na = "")

res_info <- res[,c("proid","description","geneid","symbol")]
res_info <- unique(res_info)
names(res_info) <- c("protein_id", "protein_name", "gene_id", "gene_name")
write.table(res_info, file = "protein.info", sep = "\t", col.names = T, row.names = F, quote = F)
