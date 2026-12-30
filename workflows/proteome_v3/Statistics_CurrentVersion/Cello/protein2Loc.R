library(dplyr)
library(stringr)

args <- commandArgs(T)
path <- as.character(args[1])
type <- as.character(args[2])
setwd(path)

celresult <- read.table("cello_result.txt",header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)
line <- grep("SeqID", celresult$V1)
split <- grep("---", celresult$V1)

protein2Loc <- data.frame(matrix(nrow = length(line),ncol = 2))
colnames(protein2Loc) <- c("Protein ID", "SubLocations")
protein2Loc$`Protein ID` <- celresult$V1[line]
protein2Loc$`Protein ID` <- str_replace_all(protein2Loc$`Protein ID`,"SeqID: ","")
protein2Loc$`Protein ID` <- str_replace_all(protein2Loc$`Protein ID`," ","")
protein2Loc$SubLocations <- celresult$V1[split - 1]
protein2Loc$SubLocations <- str_replace_all(protein2Loc$SubLocations," ","") %>% str_replace_all("[0-9].*$", "") %>% str_replace_all("\\(.*\\)", "") 
protein2Loc <- protein2Loc [-grep ("Unknown",protein2Loc$SubLocations),]
if (type == "eu_m"){
  if(length(grep ("Cellwall",protein2Loc$SubLocations))>0){
  protein2Loc <- protein2Loc [-grep ("Cellwall",protein2Loc$SubLocations),]
 }
}
write.table(protein2Loc,"protein2Loc.txt",sep = '\t', col.names = TRUE, row.names = FALSE,quote = F)
