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
outpath <- "1_seqsProcess/1.2_reads2TaxonAnno/1.2.2_TaxonAbdByReads"
tmpAbd <- fread(paste0(tmpPath,"/taxa_table_RC.tsv"))
samples <- colnames(tmpAbd)[-c(1,length(colnames(tmpAbd)))]

myfunc <- function(x,type){
  str_extract(x,pattern=paste0(type,"_.*")) %>% str_replace(.,";.*","") %>% str_replace_na() 
}
tmpAbd[,`:=`(
  d=myfunc(taxonomy,"d"),
  p=myfunc(taxonomy,"p"),
  c=myfunc(taxonomy,"c"),
  o=myfunc(taxonomy,"o"),
  f=myfunc(taxonomy,"f"),
  g=myfunc(taxonomy,"g"),
  s=myfunc(taxonomy,"s")
)]
tmpAbd[,taxonomy:=NULL]

myfunc <- function(x,type){
  paste0(type,"_Unclassified_",x) %>% 
    str_replace(.,paste0(type,"_Unclassified_[dpcofg]_Unclassified"),paste0(type,"_Unclassified")) %>%
    str_replace(.,paste0(type,"_Unclassified_Unclassified"),paste0(type,"_Unclassified")) %>%
    str_replace(.,paste0("^",type,"_Unclassified$"),"Unclassified")
}
tmpAbd[d==""|d=="NA"|d=="d_Unclassified",d:="Unclassified"]
tmpAbd[p==""|p=="NA"|p=="p_Unclassified",p:=myfunc(d,"p")]
tmpAbd[c==""|c=="NA"|c=="c_Unclassified",c:=myfunc(p,"c")]
tmpAbd[o==""|o=="NA"|o=="o_Unclassified",o:=myfunc(c,"o")]
tmpAbd[f==""|f=="NA"|f=="f_Unclassified",f:=myfunc(o,"f")]
tmpAbd[g==""|g=="NA"|g=="g_Unclassified",g:=myfunc(f,"g")]
tmpAbd[s==""|s=="NA"|s=="s_Unclassified",s:=myfunc(g,"s")]
colnames(tmpAbd)[(ncol(tmpAbd)-6):ncol(tmpAbd)] <- c("domain","phylum","class","order","family","genus","species")

getTaxaTable <- function(data,samples,level){
  levels <- c("domain","phylum","class","order","family","genus","species")
  levels <- levels[1:which(levels==level)]
  data <- data[!"",lapply(.SD,sum),on=level,by=levels,.SDcols=samples]
  data <- data[,taxonomy:=apply(.SD[,levels,with=F],1,function(x){str_c(x,collapse=";") }) ]
  data <- data[,ORDER:=apply(.SD[,samples,with=F],1,sum)][order(ORDER,decreasing=T),][,ORDER:=NULL][]
  data <- data[,SUM:=apply(.SD[,samples,with=F],1,sum)][SUM>0,][,SUM:=NULL][]
  temp_abd2 <- data[,.SD,.SDcols=c(level,samples,"taxonomy")][,lapply(.SD, function(x){gsub("'|#","",x)})]
  output <- paste0(outpath,"/taxa_table_",level,"_RC.tsv")
  fwrite(temp_abd2, output, quote = F,sep = "\t",col.names = T)
}

taxa <- c("phylum","class","order","family","genus","species")
for(taxon in taxa){
  getTaxaTable(data = tmpAbd,samples,level=taxon)
}


