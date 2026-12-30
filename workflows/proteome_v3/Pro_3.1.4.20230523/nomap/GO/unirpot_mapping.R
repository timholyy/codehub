suppressMessages(library(dplyr))
suppressMessages(library(foreach))
suppressMessages(library(doSNOW))
suppressMessages(library(doParallel))
library(RSQLite)

args <- commandArgs(T)
project_prefix <- as.character(args[1])

get_info <- function(proid){
  library(RSQLite)
  #connected uniprot database
  con <- dbConnect(SQLite(), "/database/uniprot/uniprot.db")
  query <- dbSendQuery(con, paste0("SELECT * FROM uniprot WHERE Entry='", uniprot_id[i], "'"))
  query.result <- dbFetch(query)
  dbClearResult(query)
  dbDisconnect(con)
  if(nrow(query.result) == 0){
    query.result <- data.frame(uniprotid = uniprot_id[i], goid = NA, organism = NA, protein_name = NA, 
                               gene_id = NA, gene_name = NA, stringsAsFactors = F)
  }else{
    query.result <- data.frame(uniprotid = uniprot_id[i], goid = unlist(lapply(strsplit(query.result$GO, "; ")[[1]], 
                                                                               function(x){return(gsub("(^.+\\[)|(\\]$)","",x))})), 
                               organism = query.result$Organism_ID, protein_name = strsplit(query.result$Protein_names, ";")[[1]][1], 
                               gene_id = strsplit(query.result$GeneID, ";")[[1]][1], gene_name = strsplit(query.result$Gene_names, ";")[[1]][1], stringsAsFactors = F)
  }
  return(query.result)
}

uniprot_id <- read.table(file = "all_list.txt", header = F, stringsAsFactors = F) %>% as.matrix() %>% as.character()

core <- 12
cl <- makeCluster(core)
registerDoSNOW(cl)

pb <- txtProgressBar(min = 0, max = length(uniprot_id), style = 3)
progress <- function(n){setTxtProgressBar(pb, n)}
opts <- list(progress = progress)

system.time({
  res <- foreach(i = 1:length(uniprot_id), .combine = rbind, .options.snow = opts) %dopar% {
    df <- get_info(proid = uniprot_id[i])
    Sys.sleep(0.1)
    return(df)
  }
  close(pb)
  stopCluster(cl)
})

info <- unique(res[-c(2,3)])
write.table(info, file = "protein.info", sep = "\t", row.names = F, col.names = T, quote = F, na = "")

################################################################

standard_species <- read.table(file = "/database/proteome/code_Version1/GO/standard_species.txt", header = F, sep = "\t", stringsAsFactors = F)
standard_species <- standard_species$V1



go_res <- res[,-c(3:6)]

nomapping_proid <- setdiff(uniprot_id, unique(go_res[!is.na(res$goid),1]))

project_species <- res$organism
none_go_percent <- round(length(nomapping_proid)/length(uniprot_id) * 100, 2)
warning(paste0(none_go_percent, "%"), " of input uniprot ID are fail to mapping(GO)\n")

if (none_go_percent < 30){
  warning(paste0(paste0(rep("#", 100), collapse = ""),"\n#\n#\n# Mapping rate is above 70%, so you have no need of blast2go !!!\n#\n#\n", paste0(rep("#", 100), collapse = "")))
  file.create("mapping.success")
}else{
  warning(paste0(paste0(rep("#", 100), collapse = ""),"\n#\n#\n# Mapping rate is below 70%, so you should add one blastdb parameter in your command !!!\n#\n#\n", paste0(rep("#", 100), collapse = "")))
  file.create("mapping.fail")
}

proid2go <- filter(go_res, !is.na(goid))

outfile_annot <- paste0(project_prefix, "_mapping.annot")
outfile_nomapping <- paste0(project_prefix, "_nomapping", "_list.txt")

write.table(proid2go, file = outfile_annot, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(nomapping_proid, file = outfile_nomapping, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
