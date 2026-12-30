#A scripts to  run gsva and do diff
## if you have some question,please contact yanyan.shao@personalbio.cn 
suppressMessages({
library(dplyr)
library(Seurat)
library(cowplot)
library(ggplot2)
library(reshape2)
library(scales)
library(msigdbr)
library(GSVA)
library(limma)
library(stringr)
library(tidyr)
options(bitmapType='cairo')
library("optparse")
})

option_list <- list(
  make_option(c("-r", "--rds"), help="",default="All_sample_combined.rds"),
  make_option(c("-o","--out"),help="out dir",default="gsva_out"),
  make_option(c("-a","--cluster"),help="cluster compare,split by ,"),
  make_option(c("-s","--sample"),help="sample compare,split by ,"),
  make_option(c("-t","--type"),help="organism",default="hsa"),
  make_option(c("-c","--category"),help="category",default="H"),
  make_option(c("-g","--gmtfile"),help="gmtfile",default=""),
  make_option(c("-p","--compare"),help="compare file list"),
  make_option(c("-f","--compareflag"),help="compare cluster or sample in compare file list",default="cluster")

)

save_pheatmap_pdf <- function(x, filename, width=7, height=7) {
  stopifnot(!missing(x))
  stopifnot(!missing(filename))
  pdf(filename, width=width, height=height)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}

save_pheatmap_png <- function(x, filename, width=7, height=7) {
  stopifnot(!missing(x))
  stopifnot(!missing(filename))
  png(filename, width=width, height=height)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}


opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

species=opt$type
species.db=switch(species,
             "hsa"='Homo sapiens',
             "mmu"='Mus musculus',
             "dre"='Danio rerio',
             "rattus_norvegicus"='Rattus norvegicus'
)


if(!dir.exists(opt$out)){
  dir.create(opt$out)
}

ca_list <- strsplit2(opt$category,split = ",")

dbx<-data.frame()

for (ca in ca_list) {
    tmp <- msigdbr(species =species.db , category = ca)
    head(tmp)
    db_temp <- msigdbr(species =species.db , category = ca)[,c(1,3,4)]
    dbx<-rbind(dbx,db_temp)
}

head(dbx)
dbx$gs_name <- str_replace(dbx$gs_name , "HALLMARK_","")
#split data frame 2 list
gsva_sets<- dbx %>% split(x = .$gene_symbol, f = .$gs_name)
print("test")
head(gsva_sets)
if(opt$gmtfile!=""){
    gmtf <- read.table(opt$gmtfile,sep="\t",header=T)
    gmtfs <- gmtf %>% as_tibble() %>% separate_rows(gene_symbol, sep = ",")
    gsva_sets<- gmtfs %>% split(x = .$gene_symbol, f = .$gs_name)
}

#load rds and subset cluster/sample

seurat_obj <- readRDS(opt$rds)
if(is.null(opt$cluster)){
  print("use all cluster")
}else{
  cluster <- unlist(strsplit(opt$cluster,split=","))
  print("subset data")
  seurat_obj <-subset(seurat_obj,seurat_clusters==cluster)
}

if(is.null(opt$sample)){
  print("use all sample")
}else{
  sample <- unlist(strsplit(opt$sample,split=","))
  print("subset data")
  seurat_obj <-subset(seurat_obj,sample==sample)
}
##run gsva 
head(seurat_obj@assays$RNA@data)
exp_mat_all <- as.matrix(seurat_obj@assays$RNA@data)
pathway_gesa_all <- gsva(exp_mat_all, gsva_sets, kcdf="Gaussian",method = "zscore",parallel.sz=5)
#write.table(pathway_gesa,file = paste0(opt$out,"/gsva_pathway_results.tsv"),sep="\t")

if(opt$compareflag=="sample"){
    Idents(seurat_obj) <- seurat_obj@meta.data$sample
}
if(opt$compareflag=="group"){
    Idents(seurat_obj) <- seurat_obj@meta.data$group
}
## do limma different test 
compare_file<-read.table(opt$compare,col.names =c("comp1","comp2"),sep="\t",colClasses = c("character"))

#design <- model.matrix(~0+factor(Idents(seurat_obj)))
#head(design)
#colnames(design) <- unique(Idents(seurat_obj))
#head(design)
#rownames(design) <- rownames(seurat_obj@meta.data)


for(celltype in unique(seurat_obj@meta.data$clutser_anno)){
    cPRO <-seurat_obj[,seurat_obj@meta.data$clutser_anno %in% celltype]
    exp_mat <- as.matrix(cPRO@assays$RNA@data)
    pathway_gesa <- gsva(exp_mat, gsva_sets, kcdf="Gaussian",method = "ssgsea",parallel.sz=5)
    design <- model.matrix(~0+factor(Idents(cPRO)))
    colnames(design) <- unique(Idents(cPRO))
    rownames(design) <- rownames(cPRO@meta.data)
    #write.table(pathway_gesa,file = paste0(opt$out,"/gsva_pathway_results.tsv"),sep="\t")
    for (id in 1:nrow(compare_file)) {
        compare_line=compare_file[id,]
        comp1 <- compare_line$comp1
        comp2 <- compare_line$comp2
        compare_list <- paste0(comp1,"-",comp2)
        print(compare_list)

        contrast.matrix <- makeContrasts(compare_list,levels = design)
        gsva_temp <- as.matrix(pathway_gesa)
        gsva_temp <- as.matrix(gsva_temp[,rownames(design)])
        fit=lmFit(gsva_temp,design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2=eBayes(fit2)
        allDiff_pair=topTable(fit2,adjust='fdr',number=Inf)
        allDiff_pair<-allDiff_pair%>%tibble::rownames_to_column("geneset")
        write.table(x = allDiff_pair,paste0(opt$out,"/",compare_list,".tsv"),sep = "\t",row.names = F,quote=F)
   
        if(nrow(allDiff_pair)<25){
        diff_df <- allDiff_pair[c(order(allDiff_pair$t,decreasing = T)),]
        }else{
            diff_df <- allDiff_pair[c(order(allDiff_pair$t,decreasing = T)[1:25],order(allDiff_pair$t,decreasing = F)[1:25]),]
        }
        diff_df<-diff_df[order(diff_df$t,decreasing=T),]
        diff_df$geneset<-factor(diff_df$geneset,levels = diff_df$geneset)
        diff_df$color <- ifelse(diff_df$t>0,"#F06161","#274580")
        diff_df$color[diff_df$P.Value>0.05] <- "#C4BFC3"
  
        ggplot(diff_df,aes(geneset,t))+geom_bar(stat="identity",fill=diff_df$color)+
        coord_flip()+theme_bw()+geom_text(aes(label=geneset,y = 0,hjust=ifelse(t>0,yes = 1,no = 0)),size=3.0)+
        geom_hline(yintercept = c(-2,2),color = 'white',size = 0.5,lty='dashed')+
        theme(axis.text.y = element_blank(),
          axis.ticks.y=element_blank(),
          text=element_text(family = "serif"),
          panel.grid  = element_blank())+
       ylim(c(min(diff_df$t-1),max(diff_df$t+5)))+ylab(paste0("t value of GSVA score,",comp1," vs ",comp2))+xlab("")
  
        ggsave(paste0(opt$out,"/",compare_list,".",celltype,".barplot.pdf"),height = 10,width = 10)
        ggsave(paste0(opt$out,"/",compare_list,".",celltype,".barplot.png"),height = 10,width = 10)
    }
}
  
all_info <-data.frame(names <- rownames(seurat_obj@meta.data),group <- Idents(seurat_obj),cluster<- seurat_obj@meta.data$celltype)
colnames(all_info) <- c("cells","Idents","cluster")
  
all_info <- subset(all_info,Idents %in%c(comp1,comp2))
all_info <- all_info[order(all_info$Idents,all_info$cluster),]

head(all_info)  
pathway_gesa_temp <- pathway_gesa_all[gsva_sets$gs_name,]
pathway_gesa_temp <- pathway_gesa_temp[,rownames(all_info)]
write.table(pathway_gesa_temp,file = paste0(opt$out,"/gsva_pathway_results.tmp.tsv"),sep="\t",quote=F)

sample_anno <- data.frame(row.names = rownames(all_info),group=all_info$Idents,cluster <- all_info$cluster)
  
p <- pheatmap::pheatmap(pathway_gesa_temp,annotation_col = sample_anno,cluster_col=F,show_colnames = F,scale = "row",color = colorRampPalette(c("navy","white","firebrick3"))(50))
  
save_pheatmap_pdf(x = p,paste0(opt$out,"/",compare_list,".heatmap.pdf"),width = 15,height = 10)
  
save_pheatmap_png(x = p,paste0(opt$out,"/",compare_list,".heatmap.png"),width = 1500,height = 1000)

cmd=paste0("ln -s /PERSONALBIO/work/singlecell/s02/software/script/GSVA/GSVA.README.docx ",opt$out)
system(cmd)
