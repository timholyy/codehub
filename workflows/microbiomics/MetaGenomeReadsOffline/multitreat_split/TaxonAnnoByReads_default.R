# library
#suppressPackageStartupMessages(library(data.table))
#suppressPackageStartupMessages(library(magrittr))
#suppressPackageStartupMessages(library(stringr))
#suppressPackageStartupMessages(library(tidyfst))
#suppressPackageStartupMessages(library(tibble))
suppressWarnings(suppressMessages(library(data.table)))
suppressWarnings(suppressMessages(library(magrittr)))
suppressWarnings(suppressMessages(library(stringr)))
suppressWarnings(suppressMessages(library(tidyfst)))
suppressWarnings(suppressMessages(library(tibble)))

# taxa table ####################################################################################################################
tmpPath <- "../2.2_reads_annotation/2.2.2_taxa_table"
outpath <- "1_seqsProcess/1.2_reads2TaxonAnno/1.2.1_TaxonAnnoByRead"

tmpAbd <- fread(paste0(tmpPath,"/taxa_table_RC.tsv"))
samples <- colnames(tmpAbd)[-c(1,length(colnames(tmpAbd)))]
tmpAbd[,
       partTaxa:=str_replace_all(taxonomy,";[pcofgs]_Unclassified","") %>% 
         str_replace_all(.,"d_Unclassified","Unclassified") %>% 
         str_replace_na()
       ][,
         taxon:=str_replace_all(partTaxa,".*;","")
         ][,`:=`(partTaxa=NULL,taxonID=NULL)
           ]
tmpAbd[,init:=str_replace_all(taxon,"([dpcofgs])_.*","\\1")]
sumDF <- tmpAbd[,lapply(.SD,sum),.SDcols = samples, by=.(init)] %>% 
  t(.) %>% cbind(sample=rownames(.),.) %>% as.data.frame()
sumDF <- sumDF[-1,]
if(!any(tmpAbd$taxon %in% "Unclassified")){
  sumDF <- cbind(sumDF,unclassified=rep(0,nrow(sumDF))) %>% as.data.frame()
}
colnames(sumDF) <- c("sampleID","domain","phylum","class","order","family","genus","species","unclassified")

output <- paste0(outpath,"/taxAnnoStat_abs.tsv")
fwrite(sumDF, output, quote = F,sep = "\t",col.names = T)

# relative
tmpDim <- dim(sumDF[,-1])
sumDF_rel <- sumDF[,-1] %>% unlist(.) %>% as.numeric(.)
dim(sumDF_rel) <- tmpDim
sumDF_rel <- apply(sumDF_rel, 1, function(x){x/sum(x)}) %>% t(.) %>% round(., digits = 6)
sumDF_rel <- data.frame(sampleID=sumDF$sampleID,sumDF_rel)
colnames(sumDF_rel) <- colnames(sumDF)
output2 <- paste0(outpath,"/taxAnnoStat_rel.tsv")
fwrite(sumDF_rel, output2, quote = F,sep = "\t",col.names = T)

