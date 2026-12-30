library(data.table)
library(tidyverse)
tb <- fread("Rawdata/20221025_140557_P20220804802-LibraryDIA_Report-protein.xls",data.table=F)

gr <- readxl::read_xlsx("血-删除第二批测序样本-20231101.xlsx",sheet="20231101")

tb2 <- tb[,c(-1:-8)]
name_mat <- str_split(string=colnames(tb2), pattern="_",simplify =T)
tb_names <- paste(name_mat[,2],name_mat[,3],sep="-")
# names(tb2) <- tb_names

tb2 <- tb2[,tb_names %in% gr$sampleg | str_detect(tb_names,"^QC")]
tb3 <- cbind(tb[,1:8],tb2)
fwrite(tb3,"Normalize/P20220804802-LibraryDIA_Report-protein_new.xls",sep="\t")

fread("Normalize/samples.txt") %>% 
    dplyr::filter(id %in% colnames(tb3)) %>% 
    # mutate(order=1:nrow(.)) %>% 
    fwrite("Normalize/samples.txt",sep="\t")

fread("Normalize/QC-svr-normalized_data.csv") %>% ncol()

fread("samples.txt",header=F) %>% 
    dplyr::filter(V1 %in% colnames(tb3)) %>% 
    fwrite("samples.txt",sep="\t")


a <- fread("Depleted_QC-SVR_P20220804802-LibraryDIA_Report-protein.xls")
head(a)

colnames(a) <- stringr::str_remove(colnames(a),"\\[\\d+\\] P20220804802_") %>%
stringr::str_remove("-H\\d_1_\\d+.d.PG.Quantity")
fwrite(a,"Depleted_QC-SVR_P20220804802-LibraryDIA_Report-protein.xls",sep="\t")



# x <- readxl::read_xlsx("质谱鉴定和定量结果/附件1_蛋白质鉴定列表.xlsx")
# ncol(x)-ncol(tb3)


tb <- fread("Depleted_P20220804802-LibraryDIA_Report-Peptide.xls",data.table=F)

tb[1:5,1:10]

gr <- readxl::read_xlsx("血-删除第二批测序样本-20231101.xlsx",sheet="20231101")

tb2 <- tb[,c(-1:-10)]
name_mat <- str_split(string=colnames(tb2), pattern="_",simplify =T)
tb_names <- paste(name_mat[,2],name_mat[,3],sep="-")
# names(tb2) <- tb_names

tb2 <- tb2[,tb_names %in% gr$sampleg | str_detect(tb_names,"^QC")]
tb3 <- cbind(tb[,1:10],tb2)
# name_mat <- str_split(string=colnames(tb3), pattern="_",simplify =T)
# tb_names <- paste(name_mat[,2],name_mat[,3],sep="_")

# colnames(tb3) <- c(colnames(tb)[1:10], str_remove(tb_names,pattern="-H.+")[-1:-10])
fwrite(tb3,"Depleted_P20220804802-LibraryDIA_Report-Peptide.xls",sep="\t")




fread("samples.txt",header=F) # 238
b <- fread("Depleted_P20220804802-LibraryDIA_Report-Peptide.xls",sep="\t")

a <- fread("Depleted_QC-SVR_P20220804802-LibraryDIA_Report-protein.xls")
