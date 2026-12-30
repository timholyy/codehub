library(openxlsx)
library(XML)
library(plyr)
library(xml2)
library(dplyr)
library(stringr)

args <- commandArgs(T)
path <- as.character(args[1])
setwd(path)

# celloxml <- xmlParse("swissprot_mouse.xml")
# root <- xmlRoot(celloxml)
# 
# table<-xmlToDataFrame(nodes = getNodeSet(celloxml, "/comment/subcellularLocation/location"))
# 
# celloxml <- read_xml("swissprot_mouse.xml")
# nodes <- xml_find_all(celloxml,"comment") %>% xml_find_all("subcellularLocation") %>% xml_find_all("location")

cello <- read.xlsx("subcellular.xlsx", sheet = 1)
cello$cello <- str_replace_all(cello$`Subcellular.location.[CC]`, " \\{.*?\\}", "")%>% str_replace_all("\\[.*?\\]: ", "") %>% str_replace_all("SUBCELLULAR LOCATION: ", "") %>% str_replace_all("Note=.*$", "") 
cello$cello <- str_replace_all(cello$cello, "\\. ", ";") %>% str_replace_all(", ", ";") %>% str_replace_all("; ", ";")
cello$cello <- str_replace_all(cello$cello, "\\.$", "") %>% str_replace_all(";$", "")%>% str_replace_all("\\.", "")

Protein2Loc <- cello[,c(1,ncol(cello))]
Protein2Loc[Protein2Loc == ""] <- NA
Protein2Loc <- na.omit(Protein2Loc)
colnames(Protein2Loc) <- c("Protein ID","SubLocations")

for(i in 1:nrow(Protein2Loc)){
  location <- unique(unlist(str_split(Protein2Loc$SubLocations[i], ";")))
  Protein2Loc$SubLocations[i] <- paste(location, collapse = ";")
}


write.table(Protein2Loc, paste0(path,"protein2Loc.txt"), sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)

