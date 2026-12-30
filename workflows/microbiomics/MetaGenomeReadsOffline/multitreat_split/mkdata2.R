# library
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(stringr))
#options(fst_threads =10)
# function difine ####################################################################################################################
## func_summarise 
func_summarise <- function(dt,samples,method="RC",group_by){
    UseMethod('func_summarise')
} 

func_summarise.default <- function(dt,samples,method="RC",group_by){    
    if(method == "RC"){
      dt[!"",lapply(.SD,sum),on=group_by[1],by=group_by,.SDcols=samples]
    }else if(method == "PPM"){
      dt[ 
          j=c(.SD[,1], lapply(.SD[,-1],function(x){x/sum(x)*10^6})),
          .SDcols = c(group_by,samples)
        ][
          i=!"",
          j=lapply(.SD, function(x){sum(x)}),
          on=group_by,
          by=group_by,
          .SDcols=samples
        ]
    }else if(method == "RPKM"){
      dt[ 
          j=c(.SD[,group_by,with=F], lapply(.SD[,samples,with=F],function(x){x/length/sum(x)*10^9})),
          .SDcols=c(group_by,samples)
        ][
          i=!"",
          j=lapply(.SD, function(x){sum(x)}),
          on=group_by[1],
          by=group_by,
          .SDcols=samples
        ]
    }else if(method == "TPM"){
        dt[ 
            j=c(.SD[,group_by,with=F], lapply(.SD[,samples,with=F],function(x){x/length})),
            .SDcols=c(group_by,samples)
          ][
            j=c(.SD[,group_by,with=F], lapply(.SD[,samples,with=F],function(x){x/sum(x)*10^6 })),
            .SDcols=c(group_by,samples)
          ][
            i=!"",
            j=lapply(.SD, function(x){sum(x)}),
            on=group_by[1],
            by=group_by,
            .SDcols=samples
          ]
    }
}

func_summarise.fst_table <- function(dt,samples,method="RC",group_by){   
    dt <- dt %>% select_fst(cols=c(samples,group_by,"length")) 
    func_summarise.default(dt,samples,method,group_by)
}

step_num <- 24
print_log <- function(info){
    step_num <<- step_num+1
    writeLines(paste0(format(Sys.time(), "%H:%M:%S "), " => step ",step_num,": ",info))
}

#################################################################
# 创建目录  
root_dir <- "./"       ## mgcloud
pubs <- paste0(root_dir,"pubs")
raws <- paste0(root_dir,"raws")                    ## 存放结果
results_origin <- paste0(raws,"/results_origin")    ## 存放结果
## 具体的结果路径 1.5.2 / 1.5.4
gsetTaxon_dir <- paste0("1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes")
gsetFunc_dir <- paste0("1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes")

# ## shanghai vs nanjing
# place <- unlist(strsplit(getwd(),split = "/"))[2]
# if (place == "PERSONALBIO"){
#     pipline_path <- "/PERSONALBIO/Work/Rd/Rd01/MetaGenome/createDataSet"
#     database_path <- "/PERSONALBIO/Work/Rd/Rd01/MetaGenome/database/metagenome/geneset/"
# } else if (place == "Business"){
#     pipline_path <- "/Business/psn_company/mb03/MetaGenome/createDataSet"
#     database_path <- "/Business/psn_company/mb03/MetaGenome/database/metagenome/geneset/"
# } else {
#     print("错误：无法判断你是在南京还是在上海集群")
# }

argv <- commandArgs(TRUE)
if(length(argv) > 0){
  MetaGenomeDIR <- argv[1]
}else{
  print("please give the MetaGenome path.")
}

pipline_path <- paste0(MetaGenomeDIR,"/createDataSet/")
database_path <- paste0(MetaGenomeDIR,"/database/metagenome/geneset/")

# print(pipline_path)
# print(database_path)
## 输入数据路径(项目结果路径)
# func_dir <- "2.4_function_annotation"
# abd_dir <- "2.6_gene_abundance"

## 读取 mkdata1.R生成的group.csv文件
group_file <- fread("group.tsv",header=T,sep="\t")
samples <- group_file[,SampleID]

# KEGG pathway
#################################################################################################################################
KEGGpathway_des_path <- paste0(database_path, "KEGG_pathways_info.tsv")
KEGGpathway_des <- fread(KEGGpathway_des_path,header=F,sep="\t",col.names=c("KEGG_L3","description"),key="KEGG_L3")

KEGG_L3_RC_path <- paste0(gsetFunc_dir,"/KEGG_L3_RC_tmp.tsv" )
KEGG_L3_RPKM_path <- paste0(gsetFunc_dir,"/KEGG_L3_RPKM_tmp.tsv" )
KEGG_L3_TPM_path <- paste0(gsetFunc_dir,"/KEGG_L3_TPM_tmp.tsv" )
KEGG_L3_RC=fread(KEGG_L3_RC_path,key="pathway")[,KEGG_L3:=pathway][,.SD,.SDcols=c("KEGG_L3",samples)]
temp=KEGG_L3_RC[,..samples]/KEGG_L3_RC[,..samples]
temp=temp[,lapply(.SD, function(x)ifelse(is.nan(x),0,x))]

KEGG_L3_RPKM=fread(KEGG_L3_RPKM_path,key="pathway")[KEGG_L3_RC$KEGG_L3,..samples]*temp
KEGG_L3_TPM=fread(KEGG_L3_TPM_path,key="pathway")[KEGG_L3_RC$KEGG_L3,..samples]*temp


KEGG_L3_RPKM=KEGG_L3_RPKM[,KEGG_L3:=KEGG_L3_RC$KEGG_L3]
KEGG_L3_TPM=KEGG_L3_TPM[,KEGG_L3:=KEGG_L3_RC$KEGG_L3]

KEGG_L3_RC=KEGGpathway_des[KEGG_L3_RC,on="KEGG_L3"]
KEGG_L3_RPKM=KEGGpathway_des[KEGG_L3_RPKM,on="KEGG_L3"]
KEGG_L3_TPM=KEGGpathway_des[KEGG_L3_TPM,on="KEGG_L3"]

setcolorder(KEGG_L3_RC,c("KEGG_L3",samples,"description"))
setcolorder(KEGG_L3_RPKM,c("KEGG_L3",samples,"description"))
setcolorder(KEGG_L3_TPM,c("KEGG_L3",samples,"description"))

fwrite(KEGG_L3_RC,paste0(gsetFunc_dir,"/KEGG_L3_RC.tsv"),col.names=T,sep="\t")
fwrite(KEGG_L3_RPKM,paste0(gsetFunc_dir,"/KEGG_L3_RPKM.tsv"),col.names=T,sep="\t")
fwrite(KEGG_L3_TPM,paste0(gsetFunc_dir,"/KEGG_L3_TPM.tsv"),col.names=T,sep="\t")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#
# print("KEGG pathway done")

## KEGG_L1-L3
#################################################################################################
KEGG_L1=str_split(KEGG_L3_RC$description,"; ",simplify=T)[,1]
KEGG_L1_RC=func_summarise(KEGG_L3_RC[,KEGG_L1:=KEGG_L1],samples,method="RC",group_by="KEGG_L1")
KEGG_L1_RPKM=func_summarise(KEGG_L3_RPKM[,KEGG_L1:=KEGG_L1],samples,method="RC",group_by="KEGG_L1")
KEGG_L1_TPM=func_summarise(KEGG_L3_TPM[,KEGG_L1:=KEGG_L1],samples,method="RC",group_by="KEGG_L1")

fwrite(KEGG_L1_RC,paste0(gsetFunc_dir,"/KEGG_L1_RC.tsv"),col.names=T,sep="\t")
fwrite(KEGG_L1_RPKM,paste0(gsetFunc_dir,"/KEGG_L1_RPKM.tsv"),col.names=T,sep="\t")
fwrite(KEGG_L1_TPM,paste0(gsetFunc_dir,"/KEGG_L1_TPM.tsv"),col.names=T,sep="\t")

KEGG_L2=str_split(KEGG_L3_RC$description,"; ",simplify=T)[,2]
KEGG_L2_RC=func_summarise(KEGG_L3_RC[,KEGG_L2:=KEGG_L2],samples,method="RC",group_by="KEGG_L2")
KEGG_L2_RPKM=func_summarise(KEGG_L3_RPKM[,KEGG_L2:=KEGG_L2],samples,method="RC",group_by="KEGG_L2")
KEGG_L2_TPM=func_summarise(KEGG_L3_TPM[,KEGG_L2:=KEGG_L2],samples,method="RC",group_by="KEGG_L2")

fwrite(KEGG_L2_RC,paste0(gsetFunc_dir,"/KEGG_L2_RC.tsv"),col.names=T,sep="\t")
fwrite(KEGG_L2_RPKM,paste0(gsetFunc_dir,"/KEGG_L2_RPKM.tsv"),col.names=T,sep="\t")
fwrite(KEGG_L2_TPM,paste0(gsetFunc_dir,"/KEGG_L2_TPM.tsv"),col.names=T,sep="\t")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#
# print("KEGG_L1-L3 done")

# MetaCyc pathway
#################################################################################################
#MetaCycpathway_des_path="mgcloud/database/MetaCyc_pathway_description.tsv"   
MetaCycpathway_des_path <- paste0(database_path, "map_metacyc-pwy_name.txt.gz")     ## from humann3
MetaCycpathway_des <- fread(MetaCycpathway_des_path,header=F,sep="\t",col.names=c("MetaCyc_Pathway","description"),key="MetaCyc_Pathway")

MetaCyc_Pathway_RC_path <- paste0(gsetFunc_dir,"/MetaCyc_Pathway_RC_tmp.tsv" )
MetaCyc_Pathway_RPKM_path <- paste0(gsetFunc_dir,"/MetaCyc_Pathway_RPKM_tmp.tsv" )
MetaCyc_Pathway_TPM_path <- paste0(gsetFunc_dir,"/MetaCyc_Pathway_TPM_tmp.tsv" )
MetaCyc_Pathway_RC=fread(MetaCyc_Pathway_RC_path,key="pathway")[,MetaCyc_Pathway:=pathway][,.SD,.SDcols=c("MetaCyc_Pathway",samples)]
temp=MetaCyc_Pathway_RC[,..samples]/MetaCyc_Pathway_RC[,..samples]
temp=temp[,lapply(.SD, function(x)ifelse(is.nan(x),0,x))]

MetaCyc_Pathway_RPKM=fread(MetaCyc_Pathway_RPKM_path,key="pathway")[MetaCyc_Pathway_RC$MetaCyc_Pathway,..samples]*temp
MetaCyc_Pathway_TPM=fread(MetaCyc_Pathway_TPM_path,key="pathway")[MetaCyc_Pathway_RC$MetaCyc_Pathway,..samples]*temp

MetaCyc_Pathway_RPKM=MetaCyc_Pathway_RPKM[,MetaCyc_Pathway:=MetaCyc_Pathway_RC$MetaCyc_Pathway]
MetaCyc_Pathway_TPM=MetaCyc_Pathway_TPM[,MetaCyc_Pathway:=MetaCyc_Pathway_RC$MetaCyc_Pathway]

MetaCyc_Pathway_RC=MetaCycpathway_des[MetaCyc_Pathway_RC,on="MetaCyc_Pathway"]
MetaCyc_Pathway_RPKM=MetaCycpathway_des[MetaCyc_Pathway_RPKM,on="MetaCyc_Pathway"]
MetaCyc_Pathway_TPM=MetaCycpathway_des[MetaCyc_Pathway_TPM,on="MetaCyc_Pathway"]

setcolorder(MetaCyc_Pathway_RC,c("MetaCyc_Pathway",samples,"description"))
setcolorder(MetaCyc_Pathway_RPKM,c("MetaCyc_Pathway",samples,"description"))
setcolorder(MetaCyc_Pathway_TPM,c("MetaCyc_Pathway",samples,"description"))

fwrite(MetaCyc_Pathway_RC,paste0(gsetFunc_dir,"/MetaCyc_Pathway_RC.tsv"),col.names=T,sep="\t")
fwrite(MetaCyc_Pathway_RPKM,paste0(gsetFunc_dir,"/MetaCyc_Pathway_RPKM.tsv"),col.names=T,sep="\t")
fwrite(MetaCyc_Pathway_TPM,paste0(gsetFunc_dir,"/MetaCyc_Pathway_TPM.tsv"),col.names=T,sep="\t")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#
# print("MetaCyc pathway done")


# MetaCyc_L1-L3
#################################################################################################
MetaCycSuperclass_des_path <- paste0(database_path, "metacyc_superclass.tsv")     ##这个来源得确认
MetaCycSuperclass_des <- fread(MetaCycSuperclass_des_path,header=T,sep="\t",col.names=c("MetaCyc_Pathway","description"),key="MetaCyc_Pathway")

for(method in c("RC","RPKM","TPM") ){
    MetaCyc_Pathway_abd=switch(method,RC=copy(MetaCyc_Pathway_RC),RPKM=copy(MetaCyc_Pathway_RPKM),TPM=copy(MetaCyc_Pathway_TPM))

    MetaCyc_abd=MetaCycSuperclass_des[MetaCyc_Pathway_abd[,pwy_description:=description][,description:=NULL]]
    MetaCyc_L1_tmp=MetaCyc_abd[,MetaCyc_L1:=str_split(description,"\\|",simplify=T)[,1]][MetaCyc_L1!=pwy_description,][!"Superpathways",on="MetaCyc_L1"]
    MetaCyc_L1=func_summarise(MetaCyc_L1_tmp,samples,method="RC",group_by="MetaCyc_L1")
    fwrite(MetaCyc_L1,paste0(gsetFunc_dir,"/MetaCyc_L1_",method,".tsv"),col.names=T,sep="\t")
    
    MetaCyc_L2_tmp=MetaCyc_abd[,MetaCyc_L1:=str_split(description,"\\|",simplify=T)[,1]][,MetaCyc_L2:=str_split(description,"\\|",simplify=T)[,2]]
    MetaCyc_L2_tmp=MetaCyc_L2_tmp[MetaCyc_L1!=pwy_description,][MetaCyc_L2!=pwy_description,][!"Superpathways",on="MetaCyc_L1"]
    MetaCyc_L2=func_summarise(MetaCyc_L2_tmp,samples,method="RC",group_by="MetaCyc_L2")
    fwrite(MetaCyc_L2,paste0(gsetFunc_dir,"/MetaCyc_L2_",method,".tsv"),col.names=T,sep="\t")
}

# print("MetaCyc_L1-L3 done")
#################################################################################################################################
#  reads 集xml
# conf="/PERSONALBIO/Work/Rd/Rd01/MetaGenome/createDataSet/createReadSet.conf"
# source("/PERSONALBIO/Work/Rd/Rd01/MetaGenome/createDataSet/createReadSet.R")
# main("/PERSONALBIO/Work/Rd/Rd01/MetaGenome/createDataSet/createReadSet.conf")
source(paste0(pipline_path,"/createReadSet.R"))
main("/PERSONALBIO/work/microbio/m00/software/pipline/MetaGenomeOffline/multitreat_split/createReadSet.conf")
print_log("Exporting ReadSet_taxon.xml finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#

#################################################################################################################################
#  genes集xml
# source("/PERSONALBIO/Work/Mb/Mb07/MetaGenome/createDataSet/createGeneSet.R")
# source("/PERSONALBIO/Work/Mb/Mb07/MetaGenome/createDataSet/createGeneSet.conf")
source(paste0(pipline_path,"/createGeneSet.R"))
## shanghai vs nanjing
place <- unlist(strsplit(MetaGenomeDIR,split = "/"))[5]
# print(place)
if (place == "Rd01"){
    source(paste0(pipline_path,"/createGeneSet.conf"))
} else if (place == "m00"){
    source(paste0("/PERSONALBIO/work/microbio/m00/software/pipline/MetaGenomeOffline/multitreat_split","/createGeneSet_nj.conf"))
} else {
    print("错误：无法判断你是在南京还是在上海集群")
}
# source(paste0(pipline_path,"/createGeneSet.conf"))
gene_meta <- import_fst("geneMetaTable.fst")

for (type in c("taxon",  "eggNOG", "KEGG", "CAZy", "MCyc", "NCyc", "SCyc", "PCyc", "CARD","MetaCyc")) {
    getXML(gene_meta, type = type, outPath = paste0(XML_dir,"/geneSet_", type, ".xml"), base64 = T)
    print_log(paste0("Exporting GeneSet_",type,".xml finished!"))
}
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#
