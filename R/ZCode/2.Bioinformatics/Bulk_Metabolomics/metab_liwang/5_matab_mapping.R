libSources <- list.files("~/RCodes/CodeLib", recursive=TRUE, full.names=TRUE, pattern="\\.R$")
for(i in 1:length(libSources))
  source(libSources[i])

# 设置目录
data_home <- "~/Projects/Psoriasis_immue_response/IL-17/Data/"
res_home <- "~/Projects/Psoriasis_immue_response/IL-17/res/"
#setwd("/lustre/liuh")#MetaboAnalystR 图片会自动保存在默认的工作路径

library("MetaboAnalystR")
library(httr)
#代谢物ID转换
# First create a list containing a vector of the compounds to be queried (separated by a semi-colon)  
# and another character vector containing the compound id type.
# The items in the list MUST be queryList and inputType
# Valid input types are: "name", "hmdb", "kegg", "pubchem", "chebi", "metlin"
diff_meta <- read.csv(file=paste0(res_home,"diff_meta.csv"))
name.vec <- as.vector(diff_meta$Name)
toSend = list(queryList = name.vec, inputType = "name")

# The MetaboAnalyst API url
call <- "http://api.xialab.ca/mapcompounds"

# Use httr::POST to send the request to the MetaboAnalyst API
# The response will be saved in query_results
query_results <- httr::POST(call, body = toSend, encode = "json")

# Check if response is ok (TRUE)
# 200 is ok! 401 means an error has occured on the user's end.
query_results$status_code==200

# Parse the response into a table
# Will show mapping to "hmdb_id", "kegg_id", "pubchem_id", "chebi_id", "metlin_id", "smiles" 
query_results_text <- httr::content(query_results, "text", encoding = "UTF-8")
query_results_json <- RJSONIO::fromJSON(query_results_text, flatten = TRUE)
query_results_table <- t(rbind.data.frame(query_results_json))
rownames(query_results_table) <- query_results_table[,1]
write.csv(query_results_table,file =paste0(data_home,"query_results_table.csv") )
#kegg_meta <- unlist(query_results_json[["KEGG"]] )
#print(kegg_meta)
#write.csv(kegg_meta ,file =paste0(data_home,"query_results_KEGG.csv") )