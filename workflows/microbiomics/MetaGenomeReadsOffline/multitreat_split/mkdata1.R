# library
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(rjson))
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(tidyfst))
suppressPackageStartupMessages(library(tibble))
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

## taxa_summarise 保留taxonomy
taxa_summarise <- function(dt,samples,method="RC",group_by){
    UseMethod('taxa_summarise')
} 
taxa_summarise.default <- function(dt,samples,method="RC",group_by="phylum"){   
    levels <- c("domain","phylum","class","order","family","genus","species")
    if(! group_by %in% levels){stop("ERROR: choose group_by from phylum, class, order, family, genus, species! ")}
    levels <- levels[1:which(levels==group_by)]

    if(method == "RC"){
        dt[!"",lapply(.SD,sum),on=group_by,by=levels,.SDcols=samples]
    }else if(method == "PPM"){
        dt[ 
            j=c(.SD[,levels,with=F], lapply(.SD[,samples,with=F],function(x){x/sum(x)*10^6})),
            .SDcols=c(levels,samples)
          ][
            i=!"",
            j=lapply(.SD, function(x){sum(x)}),
            on=group_by,
            by=levels,
            .SDcols=samples
          ]
    }else if(method == "RPKM"){
        dt[ 
            j=c(.SD[,levels,with=F], lapply(.SD[,samples,with=F],function(x){x/length/sum(x)*10^9})),
            .SDcols=c(levels,samples)
          ][
            i=!"",
            j=lapply(.SD, function(x){sum(x)}),
            on=group_by,
            by=levels,
            .SDcols=samples
          ]
    }else if(method == "TPM"){
        dt[ 
            j=c(.SD[,levels,with=F], lapply(.SD[,samples,with=F],function(x){x/length})),
            .SDcols=c(levels,samples)
          ][
            j=c(.SD[,levels,with=F], lapply(.SD[,samples,with=F],function(x){x/sum(x)*10^6 })),
            .SDcols=c(levels,samples)
          ][
            i=!"",
            j=lapply(.SD, function(x){sum(x)}),
            on=group_by,
            by=levels,
            .SDcols=samples
          ]
    }
}
taxa_summarise.fst_table <- function(dt,samples,method="RC",group_by="phylum"){   
    dt <- dt %>% select_fst(cols=c(samples,group_by,"length")) 
    taxa_summarise.default(dt,samples,method,group_by)
}

split_rows <- function(data,by_which,pattern,Samples){
    temp <- str_split(data[,..by_which][[1]],pattern=pattern) 
    rowname_list <- sort(unique(unlist(temp)))
    temp_m <- matrix(rep(0,t=length(Samples)*length(rowname_list)),nrow=length(rowname_list) )
    rownames(temp_m)=rowname_list
    colnames(temp_m)=Samples
    for(i in 1:length(temp) ){
        for(j in 1:length(temp[[i]])){
           temp_m[temp[[i]][j],]=temp_m[temp[[i]][j],]+as.numeric(data[i,..Samples])
    }}
    temp_m <- temp_m %>% as.data.frame() %>% rownames_to_column %>% as.data.table
    colnames(temp_m)[1]=by_which
    return(temp_m)
}

step_num <- 0
print_log <- function(info){
    step_num <<- step_num+1
    writeLines(paste0(format(Sys.time(), "%H:%M:%S "), " => step ",step_num,": ",info))
}

# step 1   加载模块
print_log("Loading libraries and functions finished!")

# step 2   创建路径
#################################################################################################################################
# 创建目录  
root_dir <- "./"       ## mgcloud
pubs <- paste0(root_dir,"/pubs")
raws <- paste0(root_dir,"/raws")                    ## 存放结果
results_origin <- paste0(raws,"/results_origin")    ## 存放结果

## 具体的结果路径 1.3.3 / 1.4.2 / 1.5.2 / 1.5.4
nrGeneSet_dir = paste0(root_dir,"/1_seqsProcess/1.3_assemblyAndPrediction/1.3.3_nrGeneSet")
abdCalculation_dir = paste0(root_dir,"/1_seqsProcess/1.4_geneAbdCalculation/1.4.2_abdCalculation")
taxAnno_dir <- paste0(root_dir,"/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.1_TaxonAnnoByGenes")
gsetTaxon_dir <- paste0(root_dir,"/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.2_TaxonAbdByGenes")
funcAnno_dir <- paste0(root_dir,"/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.3_FuncAnnoByGenes")
gsetFunc_dir <- paste0(root_dir,"/1_seqsProcess/1.5_taxonFuncAnnoByGenes/1.5.4_FuncAbdByGenes")


## 输入数据路径(项目结果路径)
func_dir <- "../2.4_function_annotation"
abd_dir <- "../2.6_gene_abundance"
# database_path <- "/PERSONALBIO/Work/Rd/Rd01/MetaGenome/database/metagenome/geneset/"

# ## shanghai vs nanjing
# place <- unlist(strsplit(getwd(),split = "/"))[2]
# if (place == "PERSONALBIO"){
#     database_path <- "/PERSONALBIO/Work/Rd/Rd01/MetaGenome/database/metagenome/geneset/"
# } else if (place == "Business"){
#     database_path <- "/Business/psn_company/mb03/MetaGenome/database/metagenome/geneset/"
# } else {
#     print("错误：无法判断你是在南京还是在上海集群")
# }
# print(database_path)
args <- commandArgs(TRUE)
if(length(args) > 0){
  MetaGenomeDIR <- args[1]
}else{
  print("please give the MetaGenome path.")
}

database_path <- paste0(MetaGenomeDIR,"/database/metagenome/geneset/")
# input <- paste0(raws,"/input")  ### 不要了

## 创建文件夹
#dir.create(pubs, showWarnings=F, recursive=T, mode="0755")
#dir.create(raws, showWarnings=F, recursive=T, mode="0755")
#dir.create(results_origin, showWarnings=F, recursive=T, mode="0755")

dir.create(nrGeneSet_dir,showWarnings=F, recursive=T, mode="0755")
dir.create(abdCalculation_dir,showWarnings=F, recursive=T, mode="0755")
dir.create(taxAnno_dir, showWarnings=F, recursive=T, mode="0755")
dir.create(gsetFunc_dir, showWarnings=F, recursive=T, mode="0755")
dir.create(funcAnno_dir, showWarnings=F, recursive=T, mode="0755")
dir.create(gsetTaxon_dir, showWarnings=F, recursive=T, mode="0755")
# dir.create(input, showWarnings=F, recursive=T, mode="0755")

print_log("Making dir Tree finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


# step 3   读取map分组文件
################################################################################################################################
# sample info
group_file <- fread("group.tsv",header=T) #,select=c(1,4),col.names=c("SampleID",	"Treat1"))[,`:=`(SampleID=SampleID, SampleName=SampleID)][,.(SampleID, SampleName, Treat1)] # 这里的treat.tsv需要是样本已经重命名过的
samples <- group_file[, SampleID]
nSamples <- length(samples)
#fwrite(group_file, paste0(pubs,"/group.tsv"),col.names=T,sep="\t")

print_log("Processing sample info finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


# step 4   计算丰度
#################################################################################################################################
# cluster info 
### 读取基因聚类文件，用于丰度计算
temp_path <- paste0(func_dir,"/2.4.2_non-redundant_proteins/protein_095_cluster.tsv")
cluster <- fread(temp_path,header=F,col.names=c("geneid","gene_id"),key="gene_id")

# add abundance  ####################################################################################################################
for(sample in samples){
    cluster <- fread(paste0(abd_dir,"/",sample,".quant.sf"),
                  select=c("Name","NumReads"),
                  col.names=c("gene_id",sample),
                  key="gene_id")[cluster,nomatch=0]
}
gene_abd <- cluster[,lapply(.SD,sum),by=geneid,.SDcols=samples] 
rm(cluster)
gene_abd <- gene_abd[,rowsum:=rowSums(.SD[,-1])][rowsum!=0][,!"rowsum"]
setkey(gene_abd,geneid)

print_log("Processing gene abundance finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


# step 5    丰度处理
##################################################################################################################################
# add gtf  
temp_path <- paste0(func_dir,"/2.4.1_gene_prediction/predict.gtf")
gtf <- fread(temp_path,header=F,
          select=c(1,4,5,9),
          col.names=c("contig_id","start","end","geneid"),
          key="geneid")
gtf <- gtf[,length:=end-start][,-c("start","end")]
gtf[,geneid:=tstrsplit(geneid," ")[2]]
setkey(gtf,geneid)

gene_abd <- gtf[gene_abd,on="geneid"]  # on可以不写，即以key合并  等价于 gene_abd=merge(x=gene_abd,y=gtf,all.x=T)
gene_meta <- gene_abd[]  #浅复制
rm(list=c("gtf","gene_abd"))

# add completeness  ####################################################################################################################
temp_path <- paste0(func_dir,"/2.4.1_gene_prediction/gene_completeness.tsv")
gene_meta <- fread(temp_path,
                select=c("gene_id","completeness"),
                col.names=c("geneid","completeness"),
                header=T,key="geneid")[gene_meta,on="geneid"] # 0为完整，1为不完整

print_log("Processing gene info finished!")

# step 6   计算物种丰度
################################################################################################################################
# add taxa info  
temp_path <- paste0(func_dir,"/2.4.3_protein2taxonomy/pro2taxonomy_filtered.tsv")
taxa <- fread(temp_path,
           select=c(1,5),
           col.names=c("geneid","taxonomy"),
           header=F,key="geneid")[gene_meta$geneid,on="geneid"] # 新流程
#myfunc <- function(x,type){
#    str_extract(x,pattern=paste0(type,"_.*")) %>% str_replace(.,";.*","") %>% str_replace_na() 
  #修改20230531

myfunc <- function(x,type){
    str_extract(x,pattern=paste0(";",type,"_.*","|^",type,"_.*")) %>%  str_extract(.,pattern=paste0(type,"_.*")) %>% str_replace(.,";.*","") %>% str_replace_na() 
}
taxa[,`:=`(
    d=myfunc(taxonomy,"d"),
    p=myfunc(taxonomy,"p"),
    c=myfunc(taxonomy,"c"),
    o=myfunc(taxonomy,"o"),
    f=myfunc(taxonomy,"f"),
    g=myfunc(taxonomy,"g"),
    s=myfunc(taxonomy,"s")
)]
taxa[,taxonomy:=NULL]

myfunc <- function(x,type){
    paste0(type,"_Unclassified_",x) %>% 
    str_replace(.,paste0(type,"_Unclassified_[dpcofg]_Unclassified"),paste0(type,"_Unclassified")) %>%
    str_replace(.,paste0(type,"_Unclassified_Unclassified"),paste0(type,"_Unclassified")) %>%
    str_replace(.,paste0("^",type,"_Unclassified$"),"Unclassified")
}
taxa[d==""|d=="NA"|d=="p__NA",d:="Unclassified"]
taxa[p==""|p=="NA"|p=="p__NA",p:=myfunc(d,"p")]
taxa[c==""|c=="NA"|c=="c__NA",c:=myfunc(p,"c")]
taxa[o==""|o=="NA"|o=="c__NA",o:=myfunc(c,"o")]
taxa[f==""|f=="NA"|f=="c__NA",f:=myfunc(o,"f")]
taxa[g==""|g=="NA"|g=="c__NA",g:=myfunc(f,"g")]
taxa[s==""|s=="NA"|s=="c__NA",s:=myfunc(g,"s")]

colnames(taxa)=c("geneid","domain","phylum","class","order","family","genus","species")
gene_meta <- gene_meta[taxa,]
rm(taxa)
## output 
get_taxa_table <- function(data,samples,level){
    for(method in c("RC","RPKM","TPM") ){
        temp_abd=taxa_summarise(gene_meta,samples,method=method,group_by=level)
        levels=c("domain","phylum","class","order","family","genus","species")
        levels=levels[1:which(levels==level)]
        temp_abd=temp_abd[,taxonomy:=apply(.SD[,levels,with=F],1,function(x){str_c(x,collapse=";") }) ][,-(1:(length(levels)-1))]
        temp_abd=temp_abd[,ORDER:=apply(.SD[,samples,with=F],1,sum)][order(ORDER,decreasing=T),][,ORDER:=NULL][]
        temp_ncol=ncol(temp_abd)
        temp_abd=temp_abd[,c(.SD[,1],lapply(.SD[,-c(1,temp_ncol),with=F],function(x)round(x,4)),.SD[,temp_ncol,with=F])]
        fwrite(temp_abd,paste0(gsetTaxon_dir,"/taxa_table_",level,"_",method,".tsv"),col.names=T,sep="\t")
    }
}
get_taxa_table(gene_meta,samples,"phylum")
get_taxa_table(gene_meta,samples,"class")
get_taxa_table(gene_meta,samples,"order")
get_taxa_table(gene_meta,samples,"family")
get_taxa_table(gene_meta,samples,"genus")
get_taxa_table(gene_meta,samples,"species")

print_log("Processing taxonomy info finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#

# step 7   计算功能丰度 --- eggNOG
#################################################################################################################################
## eggNOG
temp_path <- paste0(func_dir,"/2.4.5_protein2function/eggNOG/OG_anno.xls")

eggAnno <- fread(temp_path, col.names = c("geneid","eggNOG_taxID","eggNOG_OG"), header=T,key="geneid")

eggAnno[eggNOG_OG %like% ".*,.*",eggNOG_ID:=apply(.SD[,2:3],1,function(x){str_replace_all(x[2],c(","=paste0("@",x[1],","),"$"=paste0("@",x[1])))})]

eggAnno[is.na(eggNOG_ID),eggNOG_ID:=str_c(eggNOG_OG,"@",eggNOG_taxID)][,`:=`(eggNOG_taxID=NULL,eggNOG_OG=NULL)]
gene_meta <- eggAnno[gene_meta,on="geneid"] 
gene_meta[is.na(eggNOG_ID),"eggNOG_ID":=""]
eggNOG_OG_des_path=paste0(database_path, "e5.og_annotations_modified.fst")  # 需要同时给出taxid和OG才能获得des
#OG_des <- fst::read_fst(OG_des_path,as.data.table=T)[gene_meta,unique(.SD),.SDcols=c("eggNOG_taxID","eggNOG_OG","eggNOG_Category","description"),on=c("eggNOG_OG","eggNOG_taxID"),nomatch=0]

eggNOG_OG_des <- fst::read_fst(eggNOG_OG_des_path,as.data.table=T)[unique(unlist(str_split(unique(gene_meta[!"", eggNOG_ID, on="eggNOG_ID"]),","))), .(eggNOG_ID,eggNOG_Category,description), on="eggNOG_ID", nomatch=0]

gene_meta <- eggNOG_OG_des[, .(eggNOG_ID,eggNOG_Category)][gene_meta, on="eggNOG_ID",  ] # 妥协，还是把eggNOG_Category存到fst数据里去把。
gene_meta_tmp <- gene_meta[eggNOG_ID!="" & is.na(eggNOG_Category),.(eggNOG_ID,geneid)]

times <- max(str_count(gene_meta_tmp[,eggNOG_ID],","))+1
cates <- dess <- c()
for (i in 1:times){
    gene_meta_tmp[, og:=sapply(eggNOG_ID,function(x){str_split(x,",",simplify=T)[i]})]

    gene_meta_tmp[, cate1:=eggNOG_OG_des[gene_meta_tmp$og, on="eggNOG_ID", eggNOG_Category]]
    gene_meta_tmp[, des1:=eggNOG_OG_des[gene_meta_tmp$og, on="eggNOG_ID", description]]
    cates <- unique(c(cates,"cate1"))
    dess <- unique(c(dess,"des1"))
    gene_meta_tmp[, eggNOG_Category:=apply(.SD, 1, function(x){paste0(unique(na.omit(x)), collapse = "")}), .SDcols=cates]
    gene_meta_tmp[, description:=apply(.SD, 1, function(x){paste0(unique(na.omit(x)), collapse = " | ")}), .SDcols=dess]
    cates <- unique(c(cates,"eggNOG_Category"))
    dess <- unique(c(dess,"description"))
}
geneid_tmp <- gene_meta[eggNOG_ID!="" & is.na(eggNOG_Category), geneid]

gene_meta[eggNOG_ID!="" & is.na(eggNOG_Category), eggNOG_Category:=gene_meta_tmp[geneid_tmp, eggNOG_Category, on="geneid"]]

eggNOG_OG_des <- rbind(eggNOG_OG_des, gene_meta_tmp[, .(eggNOG_ID, eggNOG_Category, description)])
eggNOG_OG_des1 <- unique(eggNOG_OG_des[, .(eggNOG_ID,description)])  # 存在一个OG对应多个Category的情况

eggNOG_Category <- c("D","M","N","O","T","U","V","W","Y","Z","A","B","J","K","L","C","E","F","G","H","I","P","Q","R","S","X")
des_L1 <- c(rep("Cellular Processes and Signaling",t=10),rep("Information Storage and Processing",t=5),rep("Metabolism",t=8),rep("Other",t=3))
des_L2 <- c("Cell cycle control, cell division, chromosome partitioning",
         "Cell wall/membrane/envelope biogenesis",
         "Cell motility",
         "Post-translational modification, protein turnover, and chaperones",
         "Signal transduction mechanisms",
         "Intracellular trafficking, secretion, and vesicular transport",
         "Defense mechanisms",
         "Extracellular structures",
         "Nuclear structure",
         "Cytoskeleton",
         "RNA processing and modification",
         "Chromatin structure and dynamics",
         "Translation, ribosomal structure and biogenesis",
         "Transcription",
         "Replication, recombination and repair",
         "Energy production and conversion",
         "Amino acid transport and metabolism",
         "Nucleotide transport and metabolism",
         "Carbohydrate transport and metabolism",
         "Coenzyme transport and metabolism",
         "Lipid transport and metabolism",
         "Inorganic ion transport and metabolism",
         "Secondary metabolites biosynthesis, transport, and catabolism",
         "General function prediction only",
         "Function unknown",
         "Mobilome: prophages, transposons")
eggNOG_Category_des <- data.table(eggNOG_Category,description=str_c(des_L1,"; ",des_L2))

for(method in c("RC","RPKM","TPM") ){
    ### 需要增加 des列在eggNOG_anno.xls文件中?
    eggNOG_OG_abd <- func_summarise(gene_meta,samples,method=method,group_by="eggNOG_ID")  #注意，group_by可以是向量
    eggNOG_OG_abd_temp <- eggNOG_OG_des[eggNOG_OG_abd,on="eggNOG_ID"]
    eggNOG_OG_abd <- eggNOG_OG_des1[eggNOG_OG_abd,on="eggNOG_ID"]

    eggNOG_OG_abd <- eggNOG_OG_abd[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    setcolorder(eggNOG_OG_abd,c("eggNOG_ID",samples,"description"))
    colnames(eggNOG_OG_abd)[1]="eggNOG_OG"
    fwrite(eggNOG_OG_abd,paste0(gsetFunc_dir,"/eggNOG_OG_",method,".tsv"),col.names=T,sep="\t")
    rm(eggNOG_OG_abd)
    eggNOG_cate_abd <- func_summarise(eggNOG_OG_abd_temp,samples,method="RC",group_by="eggNOG_Category")  #简单summary
    rm(eggNOG_OG_abd_temp)
    eggNOG_cate_abd <- split_rows(data=eggNOG_cate_abd,by_which="eggNOG_Category",pattern="",Samples=samples)
    eggNOG_cate_abd <- eggNOG_cate_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    eggNOG_cate_abd <- eggNOG_Category_des[eggNOG_cate_abd,on="eggNOG_Category"]
    setcolorder(eggNOG_cate_abd,c("eggNOG_Category",samples,"description"))
    fwrite(eggNOG_cate_abd,paste0(gsetFunc_dir,"/eggNOG_Category_",method,".tsv"),col.names=T,sep="\t")   # 按列求的和会比eggNOG_OG_abd.tsv大一些
    rm(eggNOG_cate_abd)
}

print_log("Processing eggNOG finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


# step 8   计算功能丰度 --- KO
#################################################################################################################################
## KO
temp_path <- paste0(func_dir,"/2.4.5_protein2function/KO/KO_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","KEGG_KO"),
                   header=T,key="geneid")[gene_meta, on="geneid"] 
gene_meta[is.na(KEGG_KO),KEGG_KO:=""]

KO_des_path=paste0(database_path,"ko_info.tsv.gz")        ## 不够完整
KO_des <- fread(KO_des_path,header=F,sep="\t",col.names=c("KEGG_KO","description"),key="KEGG_KO")
for(method in c("RC","RPKM","TPM") ){
    ### 需要增加 des列在KO_anno.xls文件中?
    KO_abd <- func_summarise(gene_meta,samples,method=method,group_by="KEGG_KO")
    KO_abd <- split_rows(data=KO_abd,by_which="KEGG_KO",pattern=",",Samples=samples)
    KO_abd <- KO_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    KO_abd <- KO_des[KO_abd,on="KEGG_KO"]
    KO_abd[is.na(description),description:="-"]
    setcolorder(KO_abd,c("KEGG_KO",samples,"description"))
    fwrite(KO_abd,paste0(gsetFunc_dir,"/KEGG_KO_",method,".tsv"),col.names=T,sep="\t")
}

print_log("Processing KEGG_KO finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


# step 9   计算功能丰度 --- EC
#################################################################################################################################
## EC
temp_path <- paste0(func_dir,"/2.4.5_protein2function/EC/EC_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","MetaCyc_EC"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(MetaCyc_EC),MetaCyc_EC:=""]

#EC_des_path="mgcloud/database/ec_level4_info.tsv.gz"   ## 不够完整
EC_des_path=paste0(database_path,"map_ec_name.txt.gz")
EC_des <- fread(EC_des_path,header=F,sep="\t",col.names=c("MetaCyc_EC","description"),key="MetaCyc_EC")[,MetaCyc_EC:=str_c("EC:",MetaCyc_EC)]

for(method in c("RC","RPKM","TPM") ){
    ### 需要增加 des列在KO_anno.xls文件中?
    EC_abd <- func_summarise(gene_meta,samples,method=method,group_by="MetaCyc_EC")
    EC_abd <- split_rows(data=EC_abd,by_which="MetaCyc_EC",pattern=",",Samples=samples)
    EC_abd[! MetaCyc_EC %like% "^EC*",MetaCyc_EC:=paste0("EC:",MetaCyc_EC)]                           ## 20230407 lhy added
    EC_abd <- func_summarise(EC_abd, samples, method = "RC", group_by = "MetaCyc_EC")               ## 20230407 lhy added
    EC_abd <- EC_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    EC_abd <- EC_des[EC_abd,on="MetaCyc_EC"]
    EC_abd[is.na(description),description:="-"]
    setcolorder(EC_abd,c("MetaCyc_EC",samples,"description"))
    fwrite(EC_abd,paste0(gsetFunc_dir,"/MetaCyc_EC_",method,".tsv"),col.names=T,sep="\t")
}

print_log("Processing MetaCyc_EC finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#

# step 10   计算功能丰度 --- cazy
#################################################################################################################################
## cazy  ##数据存在问题
temp_path <- paste0(func_dir,"/2.4.5_protein2function/CAZyme/Family_anno.xls")
gene_meta <- fread(temp_path,header=T,col.names=c("geneid","CAZy_Family"),key="geneid")[gene_meta,] 
gene_meta[is.na(CAZy_Family),CAZy_Family:=""]

CAZy_des_path=paste0(database_path,"CAZyDB.08062022.fam-activities.tsv.gz")   
CAZy_des <- fread(CAZy_des_path,header=F,sep="\t",col.names=c("CAZy_Family","description"),key="CAZy_Family")

CAZy_Class=c("GH","GT","PL","CE","AA","CBM")
CAZy_Class_des=c("Glycoside Hydrolases",
         "GlycosylTransferases",
         "Polysaccharide Lyases",
         "Carbohydrate Esterases",
         "Auxiliary Activities",
         "Carbohydrate-Binding Modules")
CAZy_Class_des <- data.table(CAZy_Class,description=CAZy_Class_des)

for(method in c("RC","RPKM","TPM") ){
    ### CAZyme_(sub)family.tsv
    CAZy_family_abd <- func_summarise(gene_meta,samples,method=method,group_by="CAZy_Family")
    CAZy_family_abd_temp <- split_rows(data=CAZy_family_abd,by_which="CAZy_Family",pattern=",",Samples=samples)
    CAZy_family_abd <- CAZy_family_abd_temp[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    CAZy_family_abd <- CAZy_des[CAZy_family_abd,on="CAZy_Family"]
    setcolorder(CAZy_family_abd,c("CAZy_Family",samples,"description"))
    CAZy_family_abd[is.na(description),description:="-"]     ## 需要补全CAZy数据库
    colnames(CAZy_family_abd)[1] = "CAZy_(sub)Family"
    fwrite(CAZy_family_abd,paste0(gsetFunc_dir,"/CAZy_(sub)Family_",method,".tsv"),col.names=T,sep="\t")
    rm(CAZy_family_abd)

    ### CAZyme_family.tsv
    CAZy_family_abd_temp[,CAZy_Family:=str_replace(CAZy_Family,"_.*","")]
    CAZy_family_abd <- func_summarise(CAZy_family_abd_temp,samples,method="RC",group_by="CAZy_Family")
    CAZy_family_abd <- CAZy_family_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    CAZy_family_abd <- CAZy_des[CAZy_family_abd,on="CAZy_Family"]
    setcolorder(CAZy_family_abd,c("CAZy_Family",samples,"description"))
    CAZy_family_abd[is.na(description),description:="-"]
    fwrite(CAZy_family_abd,paste0(gsetFunc_dir,"/CAZy_Family_",method,".tsv"),col.names=T,sep="\t")
    rm(CAZy_family_abd)

    ### CAZyme_family.tsv
    CAZy_family_abd_temp[,CAZy_Class:=str_replace(CAZy_Family,"[0-9]{1,}","")]
    CAZy_Class_abd <- func_summarise(CAZy_family_abd_temp,samples,method="RC",group_by="CAZy_Class")  #简单summary
    rm(CAZy_family_abd_temp)
    CAZy_Class_abd <- CAZy_Class_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    CAZy_Class_abd <- CAZy_Class_des[CAZy_Class_abd,on="CAZy_Class"]
    setcolorder(CAZy_Class_abd,c("CAZy_Class",samples,"description"))
    fwrite(CAZy_Class_abd,paste0(gsetFunc_dir,"/CAZy_Class_",method,".tsv"),col.names=T,sep="\t")   # 按列求的和会比eggNOG_OG_abd.tsv大一些
    rm(CAZy_Class_abd)
}

print_log("Processing CAZy finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#

# step 11   计算功能丰度 --- MCyc
#################################################################################################################################
temp_path <- paste0(func_dir,"/2.4.5_protein2function/MCyc/Family_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","MCyc_Family"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(MCyc_Family),MCyc_Family:=""]

MCycme_des_path=paste0(database_path,"MCyc_annotation.tsv.gz")
MCycme_des <- fread(MCycme_des_path,header=F,sep="\t",col.names=c("MCyc_Family","description","MCyc_Pathway"),key="MCyc_Family")
MCycme_des[,description:=str_c(MCyc_Pathway,"; ",description)]

for(method in c("RC","RPKM","TPM") ){
    MCycme_abd <- func_summarise(gene_meta,samples,method=method,group_by="MCyc_Family")
    #MCycme_abd <- split_rows(data=MCycme_abd,by_which="MCyc_Family",pattern=",",Samples=samples)
    MCycme_abd_temp <- MCycme_des[MCycme_abd,on="MCyc_Family"]
    MCycme_abd <- MCycme_abd_temp[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    setcolorder(MCycme_abd,c("MCyc_Family",samples,"description"))
    fwrite(MCycme_abd,paste0(gsetFunc_dir,"/MCyc_Family_",method,".tsv"),col.names=T,sep="\t")

    MCyc_pathway_abd <- func_summarise(MCycme_abd_temp,samples,method="RC",group_by="MCyc_Pathway")  #简单summary
    rm(MCycme_abd_temp)
    MCyc_pathway_abd <- split_rows(data=MCyc_pathway_abd,by_which="MCyc_Pathway",pattern="/",Samples=samples)    # 许多基因同时属于两个pathway
    MCyc_pathway_abd <- MCyc_pathway_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(MCyc_pathway_abd,c("MCyc_Pathway",samples))
    fwrite(MCyc_pathway_abd,paste0(gsetFunc_dir,"/MCyc_Pathway_",method,".tsv"),col.names=T,sep="\t")   # 按列求的和会比eggNOG_OG_abd.tsv大一些
    rm(MCyc_pathway_abd)
}

print_log("Processing MCycDB finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#

# step 12   计算功能丰度 --- NCyc
#################################################################################################################################
temp_path <- paste0(func_dir,"/2.4.5_protein2function/NCyc/Family_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","NCyc_Family"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(NCyc_Family),NCyc_Family:=""]

NCycme_des_path=paste0(database_path,"NCyc_annotation.tsv.gz")
NCycme_des <- fread(NCycme_des_path,header=F,sep="\t",col.names=c("NCyc_Family","description","NCyc_Pathway"),key="NCyc_Family")
NCycme_des[,description:=str_c(NCyc_Pathway,"; ",description)]

for(method in c("RC","RPKM","TPM") ){
    NCycme_abd <- func_summarise(gene_meta,samples,method=method,group_by="NCyc_Family")
    #NCycme_abd <- split_rows(data=NCycme_abd,by_which="NCyc_Family",pattern=",",Samples=samples)
    NCycme_abd_temp <- NCycme_des[NCycme_abd,on="NCyc_Family"]
    NCycme_abd <- NCycme_abd_temp[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    setcolorder(NCycme_abd,c("NCyc_Family",samples,"description"))
    fwrite(NCycme_abd,paste0(gsetFunc_dir,"/NCyc_Family_",method,".tsv"),col.names=T,sep="\t")

    NCyc_pathway_abd <- func_summarise(NCycme_abd_temp,samples,method="RC",group_by="NCyc_Pathway")  #简单summary
    rm(NCycme_abd_temp)
    NCyc_pathway_abd <- split_rows(data=NCyc_pathway_abd,by_which="NCyc_Pathway",pattern="/",Samples=samples)    # 许多基因同时属于两个pathway
    NCyc_pathway_abd <- NCyc_pathway_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(NCyc_pathway_abd,c("NCyc_Pathway",samples))
    fwrite(NCyc_pathway_abd,paste0(gsetFunc_dir,"/NCyc_Pathway_",method,".tsv"),col.names=T,sep="\t")   # 按列求的和会比eggNOG_OG_abd.tsv大一些
    rm(NCyc_pathway_abd)
}

print_log("Processing NCycDB finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


# step 13   计算功能丰度 --- PCyc
#################################################################################################################################
temp_path <- paste0(func_dir,"/2.4.5_protein2function/PCyc/Family_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","PCyc_Family"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(PCyc_Family),PCyc_Family:=""]

PCycme_des_path=paste0(database_path,"PCyc_annotation.tsv.gz") 
PCycme_des <- fread(PCycme_des_path,header=F,sep="\t",col.names=c("PCyc_Family","description","PCyc_Pathway"),key="PCyc_Family")
PCycme_des[,description:=str_c(PCyc_Pathway,"; ",description)]

for(method in c("RC","RPKM","TPM") ){
    PCycme_abd <- func_summarise(gene_meta,samples,method=method,group_by="PCyc_Family")
    #PCycme_abd <- split_rows(data=PCycme_abd,by_which="PCyc_Family",pattern=",",Samples=samples)
    PCycme_abd_temp <- PCycme_des[PCycme_abd,on="PCyc_Family"]
    PCycme_abd <- PCycme_abd_temp[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    setcolorder(PCycme_abd,c("PCyc_Family",samples,"description"))
    fwrite(PCycme_abd,paste0(gsetFunc_dir,"/PCyc_Family_",method,".tsv"),col.names=T,sep="\t")

    PCyc_pathway_abd <- func_summarise(PCycme_abd_temp,samples,method="RC",group_by="PCyc_Pathway")  #简单summary
    rm(PCycme_abd_temp)
    PCyc_pathway_abd <- PCyc_pathway_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(PCyc_pathway_abd,c("PCyc_Pathway",samples))
    fwrite(PCyc_pathway_abd,paste0(gsetFunc_dir,"/PCyc_Pathway_",method,".tsv"),col.names=T,sep="\t")   
    rm(PCyc_pathway_abd)
}

print_log("Processing PCycDB finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


## S
#################################################################################################################################
temp_path <- paste0(func_dir,"/2.4.5_protein2function/SCyc/Family_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","SCyc_Family"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(SCyc_Family),SCyc_Family:=""]
gene_meta["cysN_cysC",SCyc_Family:="cysNC",on="SCyc_Family"]

SCycme_des_path=paste0(database_path,"SCyc_annotation.tsv.gz") 
SCycme_des <- fread(SCycme_des_path,header=F,sep="\t",col.names=c("SCyc_Family","description","SCyc_Pathway"),key="SCyc_Family")
SCycme_des[,description:=str_c(SCyc_Pathway,"; ",description)]

for(method in c("RC","RPKM","TPM") ){
    SCycme_abd <- func_summarise(gene_meta,samples,method=method,group_by="SCyc_Family")
    #SCycme_abd <- split_rows(data=SCycme_abd,by_which="SCyc_Family",pattern="_",Samples=samples)
    SCycme_abd_temp <- SCycme_des[SCycme_abd,on="SCyc_Family"]
    SCycme_abd <- SCycme_abd_temp[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    setcolorder(SCycme_abd,c("SCyc_Family",samples,"description"))
    fwrite(SCycme_abd,paste0(gsetFunc_dir,"/SCyc_Family_",method,".tsv"),col.names=T,sep="\t")

    SCyc_pathway_abd <- func_summarise(SCycme_abd_temp,samples,method="RC",group_by="SCyc_Pathway")  #简单summary
    rm(SCycme_abd_temp)
    SCyc_pathway_abd <- split_rows(data=SCyc_pathway_abd,by_which="SCyc_Pathway",pattern="/",Samples=samples)    # sat 同时属于两个pathway
    SCyc_pathway_abd <- SCyc_pathway_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(SCyc_pathway_abd,c("SCyc_Pathway",samples))
    fwrite(SCyc_pathway_abd,paste0(gsetFunc_dir,"/SCyc_Pathway_",method,".tsv"),col.names=T,sep="\t")   # 按列求的和会比SCyc_Family_",method,".tsv大一些
    rm(SCyc_pathway_abd)
}

print_log("Processing SCycDB finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


#################################################################################################################################
## GO term L1 L2
temp_path <- paste0(func_dir,"/2.4.5_protein2function/GO/GO_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","GO_L2"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(GO_L2),GO_L2:=""]

GO_des_path=paste0(database_path,"GO_desp.tsv.gz")
GO_des <- fread(GO_des_path,header=F,sep="\t",col.names=c("GO_L2","GO_L2_des","GO_L1","GO_L1_des"),key="GO_L2")
GO_des[,description:=str_c(GO_L2_des,"; ",GO_L1_des)]


for(method in c("RC","RPKM","TPM") ){
    GO_L2_abd <- func_summarise(gene_meta,samples,method=method,group_by="GO_L2")
    GO_L2_abd <- split_rows(data=GO_L2_abd,by_which="GO_L2",pattern=",",Samples=samples)
    GO_L2_abd_temp <- GO_des[GO_L2_abd,on="GO_L2"]
    GO_L2_abd <- GO_L2_abd_temp[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    setcolorder(GO_L2_abd,c("GO_L2",samples,"description"))
    fwrite(GO_L2_abd,paste0(gsetFunc_dir,"/GO_L2_",method,".tsv"),col.names=T,sep="\t")

    GO_L1_abd <- func_summarise(GO_L2_abd_temp,samples,method="RC",group_by="GO_L1")  #简单summary
    rm(GO_L2_abd_temp)
    #GO_L1_abd <- split_rows(data=GO_L1_abd,by_which="GO_L1",pattern=",",Samples=samples)   
    GO_L1_abd <- GO_L1_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    GO_L1_abd <- unique(GO_des[,.(GO_L1,GO_L1_des)])[,description:=GO_L1_des][,GO_L1_des:=NULL][GO_L1_abd,on="GO_L1"]
    setcolorder(GO_L1_abd,c("GO_L1",samples,"description"))
    fwrite(GO_L1_abd,paste0(gsetFunc_dir,"/GO_L1_",method,".tsv"),col.names=T,sep="\t")   
    rm(GO_L1_abd)
}

print_log("Processing GO finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


#################################################################################################################################
## Pfam
temp_path <- paste0(func_dir,"/2.4.5_protein2function/Pfam/Accession_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","Pfam_Accession"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(Pfam_Accession),Pfam_Accession:=""]

Pfam_des_path=paste0(database_path,"pfam_info.tsv.gz")  ## 不够完整!!
Pfam_des <- fread(Pfam_des_path,header=F,sep="\t",col.names=c("Pfam_Accession","description"),key="Pfam_Accession")

for(method in c("RC","RPKM","TPM") ){
    Pfam_Accession_abd <- func_summarise(gene_meta,samples,method=method,group_by="Pfam_Accession")
    Pfam_Accession_abd <- split_rows(data=Pfam_Accession_abd,by_which="Pfam_Accession",pattern=",",Samples=samples)
    Pfam_Accession_abd <- Pfam_des[Pfam_Accession_abd,on="Pfam_Accession"]
    Pfam_Accession_abd <- Pfam_Accession_abd[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    Pfam_Accession_abd[is.na(description),description:="-"]
    setcolorder(Pfam_Accession_abd,c("Pfam_Accession",samples,"description"))
    fwrite(Pfam_Accession_abd,paste0(gsetFunc_dir,"/Pfam_Accession_",method,".tsv"),col.names=T,sep="\t")
}

print_log("Processing Pfam finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


#################################################################################################################################
## step 17 SwissProt
temp_path <- paste0(func_dir,"/2.4.5_protein2function/SwissProt/Accession_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","SwissProt_Accession"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(SwissProt_Accession),SwissProt_Accession:=""]

SwissProt_des_path=paste0(database_path,"SwissProt_desp.tsv.gz")   ## 
SwissProt_des <- fread(SwissProt_des_path,header=F,sep="\t",quote="",col.names=c("SwissProt_Accession","description"),key="SwissProt_Accession")
SwissProt_des[,SwissProt_Accession:=str_replace(SwissProt_Accession,"\\..*","")]

for(method in c("RC","RPKM","TPM") ){
    SwissProt_Accession_abd <- func_summarise(gene_meta,samples,method=method,group_by="SwissProt_Accession")
    #SwissProt_Accession_abd <- split_rows(data=SwissProt_Accession_abd,by_which="SwissProt_Accession",pattern=",",Samples=samples)
    SwissProt_Accession_abd <- SwissProt_des[SwissProt_Accession_abd,on="SwissProt_Accession"]
    SwissProt_Accession_abd <- SwissProt_Accession_abd[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    SwissProt_Accession_abd[is.na(description),description:="-"]
    setcolorder(SwissProt_Accession_abd,c("SwissProt_Accession",samples,"description"))
    fwrite(SwissProt_Accession_abd,paste0(gsetFunc_dir,"/SwissProt_Accession_",method,".tsv"),col.names=T,sep="\t")
}

print_log("Processing SwissProt finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


#################################################################################################################################
## step 18 CARD
temp_path <- paste0(func_dir,"/2.4.5_protein2function/CARD/ARO_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","ARO_Accession"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(ARO_Accession),ARO_Accession:=""]

CARD_des_path=paste0(database_path,"CARD_aro_index.tsv.gz")   ## 
CARD_des <- fread(CARD_des_path,header=T,sep="\t",quote="",col.names=c("ARO_Accession","ARO_Name","CARD_AMRgeneFamily","CARD_DrugClass","CARD_ResistanceMechanism","CARD_AROshortName"),key="ARO_Accession")


for(method in c("RC","RPKM","TPM") ){
    ARO_Accession_abd <- func_summarise(gene_meta,samples,method=method,group_by="ARO_Accession")
    #ARO_Accession_abd <- split_rows(data=ARO_Accession_abd,by_which="ARO_Accession",pattern=",",Samples=samples)
    ARO_Accession_abd_tmp <- CARD_des[ARO_Accession_abd,on="ARO_Accession"][,]
     
    CARD_name_abd <- ARO_Accession_abd_tmp[,.(CARD_AROshortName,.SD[,samples,with=F],description=str_c(ARO_Accession,ARO_Name,CARD_AMRgeneFamily,CARD_DrugClass,CARD_ResistanceMechanism,sep="; "))]

    CARD_name_abd <- CARD_name_abd[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    setcolorder(CARD_name_abd,c("CARD_AROshortName",samples,"description"))
    fwrite(CARD_name_abd,paste0(gsetFunc_dir,"/CARD_AROshortName_",method,".tsv"),col.names=T,sep="\t")

    CARD_DrugClass_abd <- func_summarise(ARO_Accession_abd_tmp,samples,method="RC",group_by="CARD_DrugClass")  #简单summary
    CARD_DrugClass_abd <- split_rows(data=CARD_DrugClass_abd,by_which="CARD_DrugClass",pattern=";",Samples=samples)   ## 属于多个gene family
    CARD_DrugClass_abd <- CARD_DrugClass_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(CARD_DrugClass_abd,c("CARD_DrugClass",samples))
    fwrite(CARD_DrugClass_abd,paste0(gsetFunc_dir,"/CARD_DrugClass_",method,".tsv"),col.names=T,sep="\t")   
    rm(CARD_DrugClass_abd)

    CARD_ResistanceMechanism_abd <- func_summarise(ARO_Accession_abd_tmp,samples,method="RC",group_by="CARD_ResistanceMechanism")  #简单summary
    CARD_ResistanceMechanism_abd <- split_rows(data=CARD_ResistanceMechanism_abd,by_which="CARD_ResistanceMechanism",pattern=";",Samples=samples)
    CARD_ResistanceMechanism_abd <- CARD_ResistanceMechanism_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(CARD_ResistanceMechanism_abd,c("CARD_ResistanceMechanism",samples))
    fwrite(CARD_ResistanceMechanism_abd,paste0(gsetFunc_dir,"/CARD_ResistanceMechanism_",method,".tsv"),col.names=T,sep="\t")   
    rm(CARD_ResistanceMechanism_abd)

    CARD_AMRgeneFamily_abd <- func_summarise(ARO_Accession_abd_tmp,samples,method="RC",group_by="CARD_AMRgeneFamily")  #简单summary
    CARD_AMRgeneFamily_abd <- split_rows(data=CARD_AMRgeneFamily_abd,by_which="CARD_AMRgeneFamily",pattern=";",Samples=samples)
    CARD_AMRgeneFamily_abd <- CARD_AMRgeneFamily_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(CARD_AMRgeneFamily_abd,c("CARD_AMRgeneFamily",samples))
    fwrite(CARD_AMRgeneFamily_abd,paste0(gsetFunc_dir,"/CARD_AMRgeneFamily_",method,".tsv"),col.names=T,sep="\t")   
    rm(CARD_AMRgeneFamily_abd)

}

print_log("Processing CARD finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


#################################################################################################################################
## step 19 VFDB
temp_path <- paste0(func_dir,"/2.4.5_protein2function/VFDB/VF_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","VFDB_VFID"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(VFDB_VFID),VFDB_VFID:=""]

VFDB_des_path=paste0(database_path,"VFs.tsv.gz")   ## 
VFDB_des <- fread(VFDB_des_path,header=T,sep="\t",quote="",select=c(1,2,3,4,6,8),col.names=c("VFDB_VFID","VFDB_VFname","VFDB_FullName","VFDB_Bacteria","VFDB_Category","VFDB_Function"),key="VFDB_VFID")

for(method in c("RC","RPKM","TPM") ){
    VFDB_VFID_abd <- func_summarise(gene_meta,samples,method=method,group_by="VFDB_VFID")
    #ARO_Accession_abd <- split_rows(data=ARO_Accession_abd,by_which="ARO_Accession",pattern=",",Samples=samples)
    VFDB_VFID_abd_tmp <- VFDB_des[VFDB_VFID_abd,on="VFDB_VFID"][,]

    VFDB_VFID_abd <- VFDB_VFID_abd_tmp[,.(VFDB_VFID,.SD[,samples,with=F],description=str_c("VFname: ",VFDB_VFname,"; FullName: ",VFDB_FullName,"; Bacteria: ",VFDB_Bacteria,"; Category: ",VFDB_Category,"; Function: ",VFDB_Function))]     
    #VFDB_VFname_abd <- VFDB_VFID_abd_tmp[,.(VFDB_VFname,.SD[,samples,with=F],description=str_c("ID: ",VFDB_VFID,"; FullName: ",VFDB_FullName,"; Bacteria: ",VFDB_Bacteria,"; Category: ",VFDB_Category,"; Function: ",VFDB_Function))]

    VFDB_VFID_abd <- VFDB_VFID_abd[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    setcolorder(VFDB_VFID_abd,c("VFDB_VFID",samples,"description"))
    fwrite(VFDB_VFID_abd,paste0(gsetFunc_dir,"/VFDB_VFID_",method,".tsv"),col.names=T,sep="\t")
    
    VFDB_VFname_abd <- func_summarise(VFDB_VFID_abd_tmp,samples,method="RC",group_by="VFDB_VFname")  #简单summary
    #VFDB_Category_abd <- split_rows(data=VFDB_Category_abd,by_which="VFDB_Category",pattern=";",Samples=samples)   ## 属于多个gene family
    VFDB_VFname_abd <- VFDB_VFname_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(VFDB_VFname_abd,c("VFDB_VFname",samples))
    fwrite(VFDB_VFname_abd,paste0(gsetFunc_dir,"/VFDB_VFname_",method,".tsv"),col.names=T,sep="\t")   
    rm(VFDB_VFname_abd)

    VFDB_Category_abd <- func_summarise(VFDB_VFID_abd_tmp,samples,method="RC",group_by="VFDB_Category")  #简单summary
    #VFDB_Category_abd <- split_rows(data=VFDB_Category_abd,by_which="VFDB_Category",pattern=";",Samples=samples)   ## 属于多个gene family
    VFDB_Category_abd <- VFDB_Category_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(VFDB_Category_abd,c("VFDB_Category",samples))
    fwrite(VFDB_Category_abd,paste0(gsetFunc_dir,"/VFDB_Category_",method,".tsv"),col.names=T,sep="\t")   
    rm(VFDB_Category_abd)

}

print_log("Processing VFDB finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


#################################################################################################################################
## step 20 PHI
temp_path <- paste0(func_dir,"/2.4.5_protein2function/PHI/Accession_anno.xls")
gene_meta <- fread(temp_path,
                   col.names=c("geneid","PHI_MolConnID"),
                   header=T,key="geneid")[gene_meta,] 
gene_meta[is.na(PHI_MolConnID),PHI_MolConnID:=""]


if(1 == 2){
    test <- fread("/PERSONALBIO/Work/Mb/Mb07/work/Metadenovo_test/mgcloud/database/phi-base_v4-13.tsv")  ## 用excel去掉不要的列
    test$Gene <- str_replace_all(test$Gene,"\t"," ") %>% str_replace_all(.,"  "," ") %>% str_replace_all(.,"\\?"," ")
    test$Function <- str_replace_all(test$Function,"\t"," ") %>% str_replace_all(.,"  "," ") %>% str_replace_all(.,"\\?"," ")
    test$'Host species' <- str_replace_all(test$'Host species',"\t"," ")  %>% str_replace_all(.,"  "," ") %>% str_replace_all(.,"\\?"," ") %>%
      str_replace_all(.," \\(related: .*\\)","") %>% str_replace_all(.," \\(no common name found\\)","")                                                                                                                                                                                            
    test$Disease <- str_replace_all(test$Disease,"\t"," ") %>% str_replace_all(.,"  "," ") %>% str_replace_all(.,"\\?"," ")                                                                                                 
    test$'Pathogen species' <- str_replace_all(test$'Pathogen species',"\t"," ") %>% str_replace_all(.,"  "," ") %>% str_replace_all(.,"\\?"," ")
    test <- test[order(PHI_MolConnID)]
    test2 <- test[1,]
    setDF(test2)
    setDF(test)
    for (i in 2:nrow(test)){
        if(test2[nrow(test2),1]==test[i,1]){
            for (j in 2:6){
                for (m in str_split(test[i,j],"; ",simplify=T)[1,]){
                    if(! m %in% str_split(test2[nrow(test2),j],"; ",simplify=T)[1,]){
                        test2[nrow(test2),j]=str_c(test2[nrow(test2),j],m,sep="; ")
                    }
                }
            }
        }else{
            test2[nrow(test2)+1,]=test[i,]
        }
    }

    fwrite(test2,"mgcloud/database/phi-base_v4-13_modified2.tsv.gz",sep="\t",quote=F)
}

PHI_des_path=paste0(database_path,"phi-base_v4-13_modified2.tsv.gz")  
PHI_des <- fread(PHI_des_path,header=T,sep="\t",quote="",col.names=c("PHI_MolConnID","PHI_GeneName","PHI_PathogenSpecies","PHI_Disease","PHI_HostSpecies","PHI_Function"),key="PHI_MolConnID")

for(method in c("RC","RPKM","TPM") ){
    PHI_MolConnID_abd <- func_summarise(gene_meta,samples,method=method,group_by="PHI_MolConnID")
    PHI_MolConnID_abd <- split_rows(data=PHI_MolConnID_abd,by_which="PHI_MolConnID",pattern=",",Samples=samples)
    PHI_MolConnID_abd_tmp <- PHI_des[PHI_MolConnID_abd,on="PHI_MolConnID"][,]
     
    PHI_MolConnID_abd <- PHI_MolConnID_abd_tmp[,.(PHI_MolConnID,.SD[,samples,with=F],description=str_c("PHI_GeneName: ",PHI_GeneName," | PHI_PathogenSpecies: ",PHI_PathogenSpecies," | PHI_Disease: ",PHI_Disease," | PHI_HostSpecies: ",PHI_HostSpecies," | PHI_Function: ",PHI_Function))]

    PHI_MolConnID_abd <- PHI_MolConnID_abd[,c(.SD[,1],lapply(.SD[,samples,with=F],function(x)round(x,4)),.SD[,"description"])]
    setcolorder(PHI_MolConnID_abd,c("PHI_MolConnID",samples,"description"))
    fwrite(PHI_MolConnID_abd,paste0(gsetFunc_dir,"/PHI_MolConnID_",method,".tsv"),col.names=T,sep="\t")

    PHI_GeneName_abd <- func_summarise(PHI_MolConnID_abd_tmp,samples,method="RC",group_by="PHI_GeneName")  #简单summary
    PHI_GeneName_abd <- split_rows(data=PHI_GeneName_abd,by_which="PHI_GeneName",pattern="; ",Samples=samples)   ## 属于多个gene family
    PHI_GeneName_abd <- PHI_GeneName_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(PHI_GeneName_abd,c("PHI_GeneName",samples))
    fwrite(PHI_GeneName_abd,paste0(gsetFunc_dir,"/PHI_GeneName_",method,".tsv"),col.names=T,sep="\t")   
    rm(PHI_GeneName_abd)

    PHI_PathogenSpecies_abd <- func_summarise(PHI_MolConnID_abd_tmp,samples,method="RC",group_by="PHI_PathogenSpecies")  #简单summary
    PHI_PathogenSpecies_abd <- split_rows(data=PHI_PathogenSpecies_abd,by_which="PHI_PathogenSpecies",pattern="; ",Samples=samples)   ## 属于多个gene family
    PHI_PathogenSpecies_abd <- PHI_PathogenSpecies_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(PHI_PathogenSpecies_abd,c("PHI_PathogenSpecies",samples))
    fwrite(PHI_PathogenSpecies_abd,paste0(gsetFunc_dir,"/PHI_PathogenSpecies_",method,".tsv"),col.names=T,sep="\t")   
    rm(PHI_PathogenSpecies_abd)

    PHI_Disease_abd <- func_summarise(PHI_MolConnID_abd_tmp,samples,method="RC",group_by="PHI_Disease")  #简单summary
    PHI_Disease_abd <- split_rows(data=PHI_Disease_abd,by_which="PHI_Disease",pattern="; ",Samples=samples)   ## 属于多个gene family
    PHI_Disease_abd <- PHI_Disease_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(PHI_Disease_abd,c("PHI_Disease",samples))
    fwrite(PHI_Disease_abd,paste0(gsetFunc_dir,"/PHI_Disease_",method,".tsv"),col.names=T,sep="\t")   
    rm(PHI_Disease_abd)

    PHI_HostSpecies_abd <- func_summarise(PHI_MolConnID_abd_tmp,samples,method="RC",group_by="PHI_HostSpecies")  #简单summary
    PHI_HostSpecies_abd <- split_rows(data=PHI_HostSpecies_abd,by_which="PHI_HostSpecies",pattern="; ",Samples=samples)   ## 属于多个gene family
    PHI_HostSpecies_abd <- PHI_HostSpecies_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(PHI_HostSpecies_abd,c("PHI_HostSpecies",samples))
    fwrite(PHI_HostSpecies_abd,paste0(gsetFunc_dir,"/PHI_HostSpecies_",method,".tsv"),col.names=T,sep="\t")   
    rm(PHI_HostSpecies_abd)

    PHI_Function_abd <- func_summarise(PHI_MolConnID_abd_tmp,samples,method="RC",group_by="PHI_Function")  #简单summary
    PHI_Function_abd <- split_rows(data=PHI_Function_abd,by_which="PHI_Function",pattern="; ", Samples=samples)   ## 属于多个gene family
    PHI_Function_abd <- PHI_Function_abd[,c(.SD[,1],lapply(.SD[,-1],function(x)round(x,4)))]
    setcolorder(PHI_Function_abd,c("PHI_Function",samples))
    fwrite(PHI_Function_abd,paste0(gsetFunc_dir,"/PHI_Function_",method,".tsv"),col.names=T,sep="\t")   
    rm(PHI_Function_abd)
}

print_log("Processing PHI-base finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


#################################################################################################################################
#step 21 输出 fst大表
export_fst(gene_meta,paste0("geneMetaTable.fst"),compress=100)
print_log("Exporting geneMetaTable finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#


#################################################################################################################################
# step 22 输出基因长度统计  1.3.3_nrGeneSet
## 输出长度分布json   
categories <- c(0,50,100,200,300,400,600,800,1000,1500,2000,2500,3000,4000,5000,max(gene_meta$length))
categories_x <- c("0-50","50-100","100-200","200-300","300-400","400-600","600-800","800-1000","1000-1500",
                  "1500-2000","2000-2500","2500-3000","3000-4000","4000-5000",paste0("5000-",max(gene_meta$length)))
for (len in rev(c(400,600,800,1000,1500,2000,2500,3000,4000,5000))){
  if( max(gene_meta$length) < len){
    categories = head(categories, -1) 
    categories_x = head(categories_x, -1) 
  }
}    #应对最大长度小于5000，或者小于4000的情况
a <- hist(gene_meta[completeness==0,length],breaks=categories)  #  完整
b <- hist(gene_meta[completeness==1,length],breaks=categories)  # 不完整

listA <- list()
listA[["name"]]="complete"
listA[["data"]]=a$counts

listB <- list()
listB[["name"]]="partial"
listB[["data"]]=b$counts

listS <- list()
listS[[1]]=listA
listS[[2]]=listB

list_hist <- list()
list_hist[["categories"]]=categories_x
list_hist[["series"]]=listS
hist_json <- jsonlite::toJSON(list_hist,auto_unbox=TRUE,pretty=TRUE)

cat(hist_json,file=paste0(nrGeneSet_dir,"/gene_length.json"),fill=T)

## 基因丰度直方图 不画奇异值  1.4.2_abdCalculation
list_stat <- list_data <- list()
y_axis <- x_axis <- y_temp <- y_temp <- c()
for(method in c("RC","RPKM","TPM") ){
    gene_abd <- func_summarise(gene_meta,samples,method=method,group_by="geneid")
    gene_stat <- gene_abd[,lapply(.SD,function(x){boxplot.stats(x[x!=0])}),.SDcols=c(samples)]
    for (i in 1:nSamples){
        list_data[[i]] = gene_stat[1,..i] %>%  unlist %>% unname %>% round(6)
      # y_temp <- gene_stat[4,..i] %>% unlist %>% unname     # error的部分，由于数值很大，不画了！！！
      # y_axis <- c(y_axis,y_temp)
      # x_axis <- rep(i-1,t=length(y_temp)) %>% c(x_axis,.)
    }
    # list_error=t(data.frame(x_axis,y_axis)) %>% unname %>% as.data.frame %>% unname 
    list_stat[[method]] = list(categories=samples,data=list_data) #,error=list_error)
}
stat_json <- rjson::toJSON(list_stat) %>% prettify()

cat(stat_json,file=paste0(abdCalculation_dir,"/boxplot.json"),fill=T)

print_log("Exporting json files finished!")
#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#-#-#-#-#—#

#################################################################################################################################
# step 23 1.5.1_物种注释情况
unclassified <- sapply(samples,function(x){gene_meta[(domain %like% "[uU]nclassified"),][!.(0), .N,on=x] })
domain <- sapply(samples,function(x){gene_meta[!(domain %like% "[uU]nclassified") & (phylum %like% "[uU]nclassified"),][!.(0), .N,on=x] })
phylum <- sapply(samples,function(x){gene_meta[!(domain %like% "[uU]nclassified") & !(phylum %like% "[uU]nclassified") & (class %like% "[uU]nclassified"),][!.(0), .N,on=x] })
class <- sapply(samples,function(x){gene_meta[!(domain %like% "[uU]nclassified") & !(phylum %like% "[uU]nclassified") & !(class %like% "[uU]nclassified") & (order %like% "[uU]nclassified"),][!.(0), .N,on=x] })
order <- sapply(samples,function(x){gene_meta[!(domain %like% "[uU]nclassified") & !(phylum %like% "[uU]nclassified") & !(class %like% "[uU]nclassified") & !(order %like% "[uU]nclassified") & (family %like% "[uU]nclassified"),][!.(0), .N,on=x] })
family <- sapply(samples,function(x){gene_meta[!(domain %like% "[uU]nclassified") & !(phylum %like% "[uU]nclassified") & !(class %like% "[uU]nclassified") & !(order %like% "[uU]nclassified") & !(family %like% "[uU]nclassified") & (genus %like% "[uU]nclassified"),][!.(0), .N,on=x] })
genus <- sapply(samples,function(x){gene_meta[!(domain %like% "[uU]nclassified") & !(phylum %like% "[uU]nclassified") & !(class %like% "[uU]nclassified") & !(order %like% "[uU]nclassified") & !(family %like% "[uU]nclassified") & !(genus %like% "[uU]nclassified") & (species %like% "[uU]nclassified"),][!.(0), .N,on=x] })
species <- sapply(samples,function(x){gene_meta[!(domain %like% "[uU]nclassified") & !(phylum %like% "[uU]nclassified") & !(class %like% "[uU]nclassified") & !(order %like% "[uU]nclassified") & !(family %like% "[uU]nclassified") & !(genus %like% "[uU]nclassified") & !(species %like% "[uU]nclassified"),][!.(0), .N,on=x] })

taxAnnoStat <- data.frame(SampleId=samples,domain,phylum,class,order,family,genus,species,unclassified)
taxAnnoStat_rel <- taxAnnoStat
taxAnnoStat_rel[,-1] <- t(apply(taxAnnoStat[,-1],1,function(x){round(x/sum(x),4)}))
fwrite(taxAnnoStat,paste0(taxAnno_dir,"/taxAnnoStat_abs.tsv"),col.names=T,sep="\t")
fwrite(taxAnnoStat_rel,paste0(taxAnno_dir,"/taxAnnoStat_rel.tsv"),col.names=T,sep="\t")
print_log("Exporting taxAnnoStat files finished!")

# step 24 1.5.3_功能注释情况
KEGG <- sapply(samples,function(x){gene_meta[!"",on="KEGG_KO"][!.(0), .N,on=x] })
MetaCyc <- sapply(samples,function(x){gene_meta[!"",on="MetaCyc_EC"][!.(0), .N,on=x] })
eggNOG <- sapply(samples,function(x){gene_meta[!"",on="eggNOG_ID"][!.(0), .N,on=x] })
CAZy <- sapply(samples,function(x){gene_meta[!"",on="CAZy_Family"][!.(0), .N,on=x] })
GO <- sapply(samples,function(x){gene_meta[!"",on="GO_L2"][!.(0), .N,on=x] })
SwissProt <- sapply(samples,function(x){gene_meta[!"",on="SwissProt_Accession"][!.(0), .N,on=x] })
Pfam <- sapply(samples,function(x){gene_meta[!"",on="Pfam_Accession"][!.(0), .N,on=x] })
CARD <- sapply(samples,function(x){gene_meta[!"",on="ARO_Accession"][!.(0), .N,on=x] })
VFDB <- sapply(samples,function(x){gene_meta[!"",on="VFDB_VFID"][!.(0), .N,on=x] })
PHI <- sapply(samples,function(x){gene_meta[!"",on="PHI_MolConnID"][!.(0), .N,on=x] })
MCyc <- sapply(samples,function(x){gene_meta[!"",on="MCyc_Family"][!.(0), .N,on=x] })
NCyc <- sapply(samples,function(x){gene_meta[!"",on="NCyc_Family"][!.(0), .N,on=x] })
PCyc <- sapply(samples,function(x){gene_meta[!"",on="PCyc_Family"][!.(0), .N,on=x] })
SCyc <- sapply(samples,function(x){gene_meta[!"",on="SCyc_Family"][!.(0), .N,on=x] })
all <- sapply(samples,function(x){gene_meta[!.(0), .N,on=x] })

funcAnnoStat <- data.frame(SampleId=samples,KEGG,MetaCyc,eggNOG,CAZy,GO,SwissProt,Pfam,CARD,VFDB,PHI,MCyc,NCyc,PCyc,SCyc)
funcAnnoStat_rel <- funcAnnoStat
funcAnnoStat_rel[,-1] <- round(funcAnnoStat[,-1]/all,4)
fwrite(funcAnnoStat,paste0(funcAnno_dir,"/funcAnnoStat_abs.tsv"),col.names=T,sep="\t")
fwrite(funcAnnoStat_rel,paste0(funcAnno_dir,"/funcAnnoStat_rel.tsv"),col.names=T,sep="\t")
print_log("Exporting funcAnnoStat files finished!")

