#.libPaths("/PERSONALBIO/work/singlecell/s00/software/R.library/library")
options(bitmapType='cairo')

library("optparse")

option_list <- list(
        make_option(c("-m", "--mt"), help="mt gene pattern , default %default",default="^MT"),
        make_option(c("-f", "--mt_cutoff"),type="integer", help="mt percent filter cutfoff , default %default",default="10"),
        make_option(c("-v", "--verbose"), help="Shown more processing information , default %default",default="False"),
        make_option(c("-t","--type"),help="organism short name,default %default",default="hsa"),
        make_option(c("-g","--gather"),help="remove batch effect methods",default="harmony"),
        make_option(c("-c","--cloud"),help="remove batch effect methods",default="TRUE",action="store_false"),
        make_option(c("-d","--double"),help="remove double",default="False",action="store_true"),
        make_option(c("-i","--immune"),help="whether is immune data",default="FALSE",action="store_true")
)
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)
library(future)
options(future.globals.maxSize= 1891289600)
library(tibble)
library(dplyr)
library(Seurat)
library(cowplot)
library(ggplot2)
library(reshape2)
library(DoubletFinder)
library(harmony)
library(dittoSeq)
library(scales)
library(data.table)
library(jsonlite)
library(RColorBrewer)
library(BiocGenerics)
library(Cairo)
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/1.profile.R")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/enrichment2.r")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/color/color.R")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/plot.r")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe/stdpipeV3/seurat.plot.R")

colors = colorls$"NPG"
# set workdir
project_dir=getwd()
if(!file.exists(project_dir)){
   dir.create(project_dir)
}

#change mt gene pattern
if(opt$type=="mmu"){
        opt$mt="^mt-"
}
if(opt$type=="hsa"){
        opt$mt="^MT-"
}

#read sample info 
sample=read.table("sample_info.txt",sep="\t",header=T)
sample_list=c(sample$sample)
sample_group=c(sample$group)

ifnb.list=list()
for(x in  c(1:nrow(sample))){
   if(opt$immune){
        datadir=paste0(project_dir,"/02_cellranger/",sample[x,][,1],"/count/sample_filtered_feature_bc_matrix")}
    else{
        datadir=paste0(project_dir,"/02_cellranger/",sample[x,][,1],"/filtered_feature_bc_matrix")
    }
   #datadir=paste0("02_cellranger/",sample[x,][,1],"/filtered_feature_bc_matrix")
   #datadir=paste0("02_cellranger/",sample[x,][,1])
   print(datadir)
   single.data<-Read10X(datadir)
   single.ob<-CreateSeuratObject(counts = single.data, project = "scRNA", min.cells = 3, min.features = 200)
   for (i in c(1:length(sample[x,]))) {
	   single.ob[[colnames(sample)[i]]]<-sample[x,][,i]
   }
   
   ifnb.list= c(ifnb.list,list(single.ob))
}

#if sample number 
if(length(sample_list)>1){
	single.ob=merge(ifnb.list[[1]],ifnb.list[2:length(ifnb.list)],add.cell.ids=sample_group)}else{
	single.ob=ifnb.list[[1]]
}

#summary cell filter 

cell_num_raw=table(single.ob$sample)
##QC ,filter low Q cell
seurat_qc_dir=paste(project_dir,"03_QC_Filter",sep="/")

if(!file.exists(seurat_qc_dir)){
   dir.create(seurat_qc_dir)
}
#save basic merge rds
# saveRDS(single.ob,paste0(seurat_qc_dir,"/Basicinfo_inter.rds"))

#get mt percentage
single.ob[["percent.mt"]] <- PercentageFeatureSet(single.ob, pattern = opt$mt)

#get hb percentage
if(opt$type=="hsa"){
	HB.genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ")
	HB.genes<-HB.genes[HB.genes %in% rownames(single.ob)]
	single.ob[["percent.HB"]] <- Seurat::PercentageFeatureSet(single.ob,features =HB.genes)
}else if(opt$type=="mmu"){
	HB.genes <- c("Hba-a1","Hba-a2","Hbb-bs","Hbb-bt")
	HB.genes<-HB.genes[HB.genes %in% rownames(single.ob)]
	single.ob[["percent.HB"]] <- Seurat::PercentageFeatureSet(single.ob,features =HB.genes)
}

##output experiment raw information
out_gene_umi=as.matrix(single.ob@meta.data)
row_name=c("Cell",rownames(out_gene_umi))
out_gene_umi=rbind(colnames(out_gene_umi),out_gene_umi)
out_gene_umi=as.data.frame(cbind(as.matrix(row_name),out_gene_umi))
write.table(out_gene_umi,file=paste(seurat_qc_dir,"Basicinfo_nGene_nUMI_mito.txt",sep="/"),sep="\t",quote=F,row.names=F,col.names=F)



#filter
cellqc.raw=VlnPlot(single.ob, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3,pt.size = 0,group.by="sample",cols=colors)
single.ob <- subset(single.ob, subset = nFeature_RNA > 400 & nFeature_RNA < 5000 & percent.mt <opt$mt_cutoff & nCount_RNA<25000)
cellqc.filter=VlnPlot(single.ob, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3,pt.size = 0,group.by="sample",cols=colors)


#plot_grid(cellqc.raw,cellqc.filter,nrow=2)
cellqc.raw/cellqc.filter
ggsave(paste(seurat_qc_dir,"cells_qc_filter.pdf",sep="/"),width = 8,height = 7)
ggsave(paste(seurat_qc_dir,"cells_qc_filter.png",sep="/"),width = 8,height = 7)

cell_num_filter=table(single.ob$sample)

filter_summary=cbind(cell_num_raw,cell_num_filter)
filter_summary=data.frame("cell_num_raw"=filter_summary[,1],"cell_num_filter"=filter_summary[,2])
filter_summary[nrow(filter_summary)+1,]=apply(filter_summary,2,sum)
rownames(filter_summary)[nrow(filter_summary)]="total"
if(length(sample_list)==1){
	rownames(filter_summary)[1]=sample_list[1]
}
filter_summary$percent=apply(filter_summary,1,function(x){round(x[2]*100/x[1],2)})

write.table(filter_summary,paste(seurat_qc_dir,"cells_filter_stat.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)

#for more than one sample
#split data by sample
#names(ifnb.list)=sample_list
seurat_exp_cluster_dir=paste(project_dir,"04_Cluster",sep="/")
if(!file.exists(seurat_exp_cluster_dir)){dir.create(seurat_exp_cluster_dir)}
if(!file.exists(paste(seurat_exp_cluster_dir,"All_sample_combined.rds",sep="/"))){
	if(length(sample_list)>1){
		ifnb.list <- SplitObject(single.ob, split.by = "sample")
		ifnb.list <- lapply(X = ifnb.list, FUN = SCTransform)
		features <- SelectIntegrationFeatures(object.list = ifnb.list, nfeatures = 3000)
		ifnb.list <- PrepSCTIntegration(object.list = ifnb.list, anchor.features = features)
        if(opt$double){
		    ifnb.list <- lapply(X = ifnb.list, FUN = function(x) {
		                x <- RunPCA(x)
               	        x <- RunUMAP(x, dims = 1:10)
		                x <- FindNeighbors(x, reduction = "pca", dims = 1:20)
        		        x <- FindClusters(x)
		                ##doublet finder need test
		                annotations <- x@meta.data$seurat_clusters
        		        sweep.res.list <- paramSweep_v3(x, PCs = 1:10,sct=T)
		                sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
		                bcmvn <- find.pK(sweep.stats)
        		        mpK<-as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))
		                ## Homotypic Doublet Proportion Estimate -------------------------------------------------------------------------------------
		                homotypic.prop <- modelHomotypic(annotations)           ## ex: annotations <- seu_kidney@meta.data$ClusteringResults
        		        double_rate <- 0.0005272+0.000007589*length(x$sample)
		                nExp_poi <- round(double_rate*length(x$sample))  ## Assuming 7.5% doublet formation rate - tailor for your dataset
		                nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
        		        x <- my_doubletFinder_v3(x, PCs = 1:10, pN = 0.25, pK = mpK, nExp = nExp_poi, reuse.pANN = FALSE,sct = T)
		                x <- my_doubletFinder_v3_1(x, PCs = 1:10, pN = 0.25, pK = mpK, nExp = nExp_poi.adj, reuse.pANN = "DF.classifications_raw", sct = T)
		                x@meta.data[,"Double_status"] <- x@meta.data$DF.classifications_raw
           		        sample_name=unique(x$sample) #get sample name
		                out_gene_umi=as.matrix(x@meta.data)
        		        row_name=c("Cell",rownames(out_gene_umi))
		                out_gene_umi=rbind(colnames(out_gene_umi),out_gene_umi)
		                out_gene_umi=as.data.frame(cbind(as.matrix(row_name),out_gene_umi))
        		        write.table(out_gene_umi,file=paste0(seurat_qc_dir,"/",sample_name,".cells_doublet_info.tsv"),sep="\t")
		                p1<-DimPlot(x, group.by="seurat_clusters")
		                p2<-DimPlot(x, group.by="Double_status",order=c("Singlet","Doublet"),cols =c("gray","red"))
        		        p1+p2
		                ggsave(paste0(seurat_qc_dir,"/",sample_name,".cells_qc_filter.pdf"),width =16,height = 7)
		                x<-subset(x,Double_status=="Singlet")
        		        x<-x
		    })
        }

		#integrat sample object
		if(opt$gather=="harmony"){
		    immune.combined<-merge(ifnb.list[[1]],ifnb.list[2:length(ifnb.list)],add.cell.ids=sample_list)%>%NormalizeData()
                VariableFeatures(immune.combined) <- SelectIntegrationFeatures(object.list = ifnb.list, nfeatures = 3000)
		    immune.combined<-ScaleData(immune.combined,feature=rownames(immune.combined)) %>% RunPCA(verbose = FALSE) %>% RunHarmony( group.by.vars = "sample")
    		immune.combined<-RunUMAP(immune.combined, reduction = "harmony", dims = 1:20)
	    	immune.combined<-RunTSNE(immune.combined, reduction = "harmony", dims = 1:20)
		    immune.combined <- FindNeighbors(immune.combined, reduction = "harmony", dims = 1:20) %>% FindClusters()
		}else{
    		immune.anchors <- FindIntegrationAnchors(object.list = ifnb.list, normalization.method = "SCT",anchor.features = features)
	    	immune.combined <- IntegrateData(anchorset = immune.anchors, normalization.method = "SCT")
		    DefaultAssay(immune.combined) <- "integrated"
		    immune.combined <- RunPCA(immune.combined,  features = VariableFeatures(object = immune.combined) ,verbose = FALSE)
    		immune.combined <- RunUMAP(immune.combined, reduction = "pca", dims = 1:20)
	    	immune.combined <- RunTSNE(immune.combined, reduction = "pca", dims = 1:20)
		    immune.combined <- FindNeighbors(immune.combined, reduction = "pca", dims = 1:20)
    		immune.combined <- FindClusters(immune.combined)
	    }
    }else{
		immune.combined<-single.ob
		immune.combined <- SCTransform(immune.combined)
		immune.combined <- RunPCA(immune.combined,  features = VariableFeatures(object = immune.combined) ,verbose = FALSE)
		immune.combined <- RunUMAP(immune.combined, reduction = "pca", dims = 1:20)
		immune.combined <- RunTSNE(immune.combined, reduction = "pca", dims = 1:20)
		immune.combined <- FindNeighbors(immune.combined, reduction = "pca", dims = 1:20)
		immune.combined <- FindClusters(immune.combined)
		annotations <- immune.combined@meta.data$seurat_clusters
		sweep.res.list <- paramSweep_v3(immune.combined, PCs = 1:10,sct=T)
		sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
		bcmvn <- find.pK(sweep.stats)
		mpK<-as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))
		homotypic.prop <- modelHomotypic(annotations)           ## ex: annotations <- seu_kidney@meta.data$ClusteringResults
		double_rate <- 0.0005272+0.000007589*length(immune.combined$sample)
		nExp_poi <- round(double_rate*length(immune.combined$sample))  ## Assuming 7.5% doublet formation rate - tailor for your dataset
		nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
		immune.combined <- my_doubletFinder_v3(immune.combined, PCs = 1:10, pN = 0.25, pK = mpK, nExp = nExp_poi, reuse.pANN = FALSE,sct = T)
		immune.combined <- my_doubletFinder_v3_1(immune.combined, PCs = 1:10, pN = 0.25, pK = mpK, nExp = nExp_poi.adj, reuse.pANN = "DF.classifications_raw", sct = T)
		immune.combined@meta.data[,"Double_status"] <- immune.combined@meta.data$DF.classifications_raw
		sample_name=unique(immune.combined$sample) #get sample name
		out_gene_umi=as.matrix(immune.combined@meta.data)
		row_name=c("Cell",rownames(out_gene_umi))
		out_gene_umi=rbind(colnames(out_gene_umi),out_gene_umi)
		out_gene_umi=as.data.frame(cbind(as.matrix(row_name),out_gene_umi))
		write.table(out_gene_umi,file=paste0(seurat_qc_dir,"/",sample_name,".cells_doublet_info.tsv"),sep="\t")
		p1<-DimPlot(immune.combined, group.by="seurat_clusters")
		p2<-DimPlot(immune.combined, group.by="Double_status",order=c("Singlet","Doublet"),cols =c("gray","red"))
		p1+p2
		ggsave(paste0(seurat_qc_dir,"/",sample_name,".cells_qc_filter.pdf"),width =16,height = 7)
		immune.combined<-subset(immune.combined,Double_status=="Singlet")

	}

	seurat_exp_cluster_dir=paste(project_dir,"04_Cluster",sep="/")
	if(!file.exists(seurat_exp_cluster_dir)){
	   dir.create(seurat_exp_cluster_dir)
	}
    rds_dir=paste(project_dir,"Rds",sep="/")
    if(!file.exists(rds_dir)){
       dir.create(rds_dir)
    }

	#save counts 2 rds 
	write.table(immune.combined[["RNA"]]@counts[1:5000,1:5000],paste(seurat_exp_cluster_dir,"cells_GeneCounts.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
	#saveRDS(immune.combined[["RNA"]]@counts,paste(seurat_exp_cluster_dir,"cells_GeneCounts.rds",sep="/"))
	#run scale pca cluster and umap

	cluster_summary=dcast(as.data.frame(table(data.frame("cluster"=Idents(immune.combined),"sample"=immune.combined$sample))),sample~cluster)
	write.table(cluster_summary,paste(seurat_exp_cluster_dir,"cluster_summary.xls",sep="/"),sep="\t",quote=F,row.names=F,col.names=T)

    DefaultAssay(immune.combined) <- "RNA"
	#cell cycling
	if(opt$type == "hsa"){
		immune.combined <- CellCycleScoring(immune.combined, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes, set.ident = FALSE)
		DimPlot(immune.combined,group.by="Phase",cols=colors)
		ggsave(paste(seurat_qc_dir,"cells_cell_cycle.pdf",sep="/"),width = 8,height = 7)
		ggsave(paste(seurat_qc_dir,"cells_cell_cycle.png",sep="/"),width = 8,height = 7)
		#cell cycle bar plot
		p<-dittoBarPlot(immune.combined, "Phase", group.by = "sample",color.panel=colors)
		ggsave(p,filename=paste(seurat_qc_dir,"cell_cycle_per_sample.pdf",sep="/"))
		ggsave(p,filename=paste(seurat_qc_dir,"cell_cycle_per_sample.png",sep="/"))
	}
       if(opt$type == "dre"){
                df <- read.table("/PERSONALBIO/work/singlecell/s02/software/script/cellcycle/cell_cycle/Danio_rerio.txt",header=T)
               immune.combined <- CellCycleScoring(immune.combined, s.features = df[df$phase=="S","geneID"], g2m.features = df[df$phase=="G2/M","geneID"], set.ident = FALSE)
                DimPlot(immune.combined,group.by="Phase")
                ggsave(paste(seurat_qc_dir,"cells_cell_cycle.pdf",sep="/"),width = 8,height = 7)
                ggsave(paste(seurat_qc_dir,"cells_cell_cycle.png",sep="/"),width = 8,height = 7)
                #cell cycle bar plot
                p<-dittoBarPlot(immune.combined, "Phase", group.by = "sample",color.panel=colors)
                ggsave(p,filename=paste(seurat_qc_dir,"cell_cycle_per_sample.pdf",sep="/"))
                ggsave(p,filename=paste(seurat_qc_dir,"cell_cycle_per_sample.png",sep="/"))
       }
	#saveRDS(object=immune.combined,paste(rds_dir,"All_sample_combined.rds",sep="/"))
}else{
	immune.combined<-readRDS(paste(rds_dir,"All_sample_combined.rds",sep="/"))
}


#ElbowPlot
ElbowPlot(immune.combined)
ggsave(paste(seurat_exp_cluster_dir,"pca.ElbowPlot.pdf",sep="/"),width = 8,height = 6)
ggsave(paste(seurat_exp_cluster_dir,"pca.ElbowPlot.png",sep="/"),width = 8,height = 6)
DefaultAssay(immune.combined) <- "RNA"
immune.combined <- NormalizeData(immune.combined)
saveRDS(object=immune.combined,paste(rds_dir,"All_sample_combined.rds",sep="/"))
avg_per_cluster=AverageExpression(immune.combined,"RNA")$RNA
colnames(avg_per_cluster)=gsub("RNA.","",colnames(avg_per_cluster),perl=T)
write.table(avg_per_cluster,paste(seurat_exp_cluster_dir,"avgExpression_cluster.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)


#find marker
#DefaultAssay(immune.combined) <- "RNA"
immune.combined <- ScaleData(immune.combined, feature=rownames(immune.combined),verbose = FALSE)

markers <- data.frame(p_val="",avg_log2FC="",pct.1="",pct.2="",p_val_adj="",cluster="",gene="")[-1,]
for( clust_num in  unique(Idents(immune.combined))){
        cluster_dir=paste(seurat_exp_cluster_dir,paste("cluster",clust_num,sep="_"),sep="/")
        if(!file.exists(cluster_dir)){
           dir.create(cluster_dir)
        }
        plan("multisession", workers = 4)
        cluster_markers <- FindMarkers(immune.combined, ident.1 = clust_num,verbose = FALSE)
        cluster_markers$cluster <- clust_num
        cluster_markers$gene <- rownames(cluster_markers)
        markers <- rbind(markers,cluster_markers)
        cluster_dir_enrich=paste(cluster_dir,"enrichment",sep="/")
        if(!file.exists(cluster_dir_enrich)){dir.create(cluster_dir_enrich)}
        rownames(cluster_markers)<-cluster_markers$gene
        if(nrow(cluster_markers)>1){
        #genelist=cluster_markers$gene
        tmp =subset(cluster_markers,p_val<0.05 & avg_log2FC>0)
        genelist=tmp$gene
        try(enrichment(species=opt$type,outDir=cluster_dir_enrich,geneList=genelist))
        write.table(cluster_markers,paste(cluster_dir,paste("cluster",clust_num,"markers.xls",sep="_"),sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
        top10_markers=cluster_markers %>%  top_n(n = 10, wt = avg_log2FC)

        VlnPlot(immune.combined, features = top10_markers$gene,pt.size = 0.1 ,ncol=5,cols=colors)
        ggsave(paste(cluster_dir,"top10gene_vilion.pdf",sep="/"),width =25,height = 7)
        ggsave(paste(cluster_dir,"top10gene_vilion.png",sep="/"),width =25,height = 7)

        FeaturePlot(immune.combined, features = top10_markers$gene, min.cutoff = "q9",ncol=5,order=T,cols=c("lightgrey", "red"))
        ggsave(paste(cluster_dir,"top10gene_umap.pdf",sep="/"),width = 20,height = 7)
        ggsave(paste(cluster_dir,"top10gene_umap.png",sep="/"),width = 20,height = 7)

        DotPlot(immune.combined, features = rev(unique(top10_markers$gene)))
        ggsave(paste(cluster_dir,"top10gene_dotplot.pdf",sep="/"),width = 15,height =15)
        ggsave(paste(cluster_dir,"top10gene_dotplot.png",sep="/"),width = 15,height =15)

}}
write.table(markers,paste(seurat_exp_cluster_dir,"all_markers.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)

#画图
Seurat.Plot(immune.combined,colors=colors,seurat_exp_cluster_dir=seurat_exp_cluster_dir,markers=markers)
#find different gene between sample for each cluster test

Idents(immune.combined)<- immune.combined$seurat_clusters
seurat_diff_cluster_dir=paste(project_dir,"05_DiffAnalysis_perCluster",sep="/")
if(!file.exists(seurat_diff_cluster_dir)){
   dir.create(seurat_diff_cluster_dir)
}

immune.combined$cluster_sample <- paste(immune.combined$group,paste("cluster",Idents(immune.combined),sep="") , sep = "_")
immune.combined$celltype <- Idents(immune.combined)
Idents(immune.combined) <- "cluster_sample"

sample_cluster_avg=AverageExpression(immune.combined,"RNA")$RNA
write.table(sample_cluster_avg,paste(seurat_diff_cluster_dir,"sample_avgExpression_cluster.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
cluster_sample=as.vector(unique(Idents(immune.combined)))


if(length(unique(sample_group))>1){
        sample_group_length=length(unique(sample_group))-1
        sample_group_length_1=length(unique(sample_group))
        for (idx in 1:sample_group_length) {
                idx_index=idx+1
                for(idx1 in idx_index:sample_group_length_1){
                        if(idx != idx1){

                        compare=paste(unique(sample_group)[idx],unique(sample_group)[idx1],sep="_vs_")
                        compare_dir=paste(seurat_diff_cluster_dir,compare,sep="/")
                        if(!file.exists(compare_dir)){
                           dir.create(compare_dir)
                        }

                        for(sub_cluster in unique(immune.combined$celltype)){
                        cp1=paste(unique(sample_group)[idx],paste("cluster",sub_cluster,sep=""),sep="_")
                        cp2=paste(unique(sample_group)[idx1],paste("cluster",sub_cluster,sep=""),sep="_")
                        if(!cp1 %in% cluster_sample || ! cp2 %in% cluster_sample){
                                # print("new");
                                next;
                        }
                        ncell1=CellsByIdentities(immune.combined,cp1)
                        ncell2=CellsByIdentities(immune.combined,cp2)
                        if (length(ncell1[[1]])<3 || length(ncell2[[1]])<3){
                                next;
                        }
                        # print(cp1)

                        cluster_compare_dir=paste(compare_dir,paste("cluster",sub_cluster,sep=""),sep="/")
                        if(!file.exists(cluster_compare_dir)){
                           dir.create(cluster_compare_dir)
                        }
                        cluster_compare_dir_enrich=paste(cluster_compare_dir,"enrichment",sep="/")
                        if(!file.exists(cluster_compare_dir_enrich)){dir.create(cluster_compare_dir_enrich)}
                            
                            start_time <- Sys.time() # 记录初始时间
                            plan("multisession", workers = 4)
                            diff.cluster=FindMarkers(immune.combined, ident.1 = cp1, ident.2 = cp2, verbose = FALSE)
                            end_time <- Sys.time() # 记录终止时间
                            pallel = end_time - start_time # 计算时间差
                            print(paste0('8个线程的时间为：',pallel,' mins'))
                            
                        diff.cluster=arrange(diff.cluster, desc(avg_log2FC))
                        write.table(diff.cluster,paste(cluster_compare_dir,"diff_gene.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
                        sub_compare_cluster1=paste(unique(sample_group)[idx],paste("cluster",unique(immune.combined$celltype),sep=""),sep="_")
                        sub_compare_cluster2=paste(unique(sample_group)[idx1],paste("cluster",unique(immune.combined$celltype),sep=""),sep="_")
                        diff.cluster$gene=row.names(diff.cluster)
                        diff.cluster_filter=subset(diff.cluster,p_val<0.05 & avg_log2FC>0)
                        top3_diff_gene=diff.cluster$gene[1:3]
                        diff_genes=diff.cluster_filter$gene
                        try(enrichment(species=opt$type,outDir=cluster_compare_dir_enrich,geneList=diff_genes))

                        plots <- VlnPlot(subset(immune.combined,idents=c(cp1,cp2)), features = top3_diff_gene, split.by = "group", group.by = "celltype",pt.size = 0, combine = FALSE,idents = c(sub_compare_cluster1,sub_compare_cluster2))
                        CombinePlots(plots = plots, ncol = 1)
                        ggsave(paste(cluster_compare_dir,"groupdiff_top3gene_vilion.pdf",sep="/"),width = 5,height = 7)
                        ggsave(paste(cluster_compare_dir,"groupdiff_top3gene_vilion.png",sep="/"),width = 5,height = 7)

                        FeaturePlot(immune.combined, features = top3_diff_gene, split.by = "group", max.cutoff = 3,  cols = c("grey", "red"),order=TRUE)
                        ggsave(paste(cluster_compare_dir,"groupdiff_top3gene_umap.pdf",sep="/"),width = 8,height = 7)
                        ggsave(paste(cluster_compare_dir,"groupdiff_top3gene_umap.png",sep="/"),width = 8,height = 7)
                        }
                        }
                }
        }
}



##prepare data for cloud 

if(opt$cloud){
	print("save data for cloud")
	cloud_dir=paste(project_dir,"cloud_dir",sep="/")
	if(!file.exists(cloud_dir)){
   		dir.create(cloud_dir)
	}
	raw_set_dir = paste(cloud_dir,"raw_set",sep="/")
	if(!file.exists(raw_set_dir)){
   		dir.create(raw_set_dir)
	}
	orgin_dir= paste(raw_set_dir,"origin",sep="/")
	if(!file.exists(orgin_dir)){
   		dir.create(orgin_dir)
	}
	info_dir_dir=paste(orgin_dir,"info_dict",sep="/")
	if(!file.exists(info_dir_dir)){
   		dir.create(info_dir_dir)
	}
	fc_list = c()
    num_list = c()
    for( i in seq(1, ncol(immune.combined@meta.data)) ){
        if ( class((immune.combined@meta.data[[i]])) == "factor" | class((immune.combined@meta.data[[i]])) == "character"){
            fc_list = c(fc_list,colnames(immune.combined@meta.data)[i])
        }else{
            num_list = c(num_list,colnames(immune.combined@meta.data)[i])
        }
    }
    fc_meta = immune.combined@meta.data[,colnames(immune.combined@meta.data) %in% fc_list] %>% 
        rownames_to_column("barcode")
    num_meta = immune.combined@meta.data[,colnames(immune.combined@meta.data) %in% num_list] %>% 
        rownames_to_column("barcode")
    write.table(fc_meta,paste0( orgin_dir, "/metadata_factor.tsv"), sep="\t", row.names = F,quote =F)
    write.table(num_meta,paste0( orgin_dir, "/metadata_numeric.tsv"), sep="\t", row.names = F,quote =F)
    # get coordinate 
    print("get coordinate")
    umap_emb = Seurat::Embeddings( immune.combined,reduction = c("umap") )
    tsne_emb = Seurat::Embeddings( immune.combined,reduction = c("tsne") )
    emb = cbind(tsne_emb,umap_emb) %>% as.data.frame() %>% tibble::rownames_to_column("barcode")
    colnames(emb) <- c("barcode","tSNE_1","tSNE_2","UMAP_1","UMAP_2")
    write.table(emb,paste0( orgin_dir, "/coordinate.tsv"), sep="\t", row.names = F,quote =F)
    # get marker 
    print("get marker ")
    Idents(immune.combined) = "seurat_clusters"
    cluster_top20_markers = markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC)
    cluster_top20_markers = cluster_top20_markers[,c("gene","p_val","avg_log2FC","pct.1","pct.2","p_val_adj","cluster")]
    write.table(cluster_top20_markers, file=paste0(info_dir_dir, "/top20_markers_of_clusters.tsv"), sep="\t", row.names = F ,quote =F)

    rownames(immune.combined@meta.data) %>% as.data.frame() %>% 
      write.table( paste0( info_dir_dir, "/cell_list.txt"), sep = "\t", row.names = F, col.names = F,quote =F )
   
    #get genelist 
    rownames(immune.combined@assays$RNA) %>% as.data.frame() %>% 
  		write.table( paste0( info_dir_dir, "/gene_list_of_RNA.txt"), sep = "\t", row.names = F, col.names = F ,quote =F)
  	rownames(immune.combined@assays$SCT) %>% as.data.frame() %>% 
  		write.table( paste0( info_dir_dir, "/gene_list_of_SCT.txt"), sep = "\t", row.names = F, col.names = F,quote =F )

  	# get rds
    print("get rds")
    data_import<-immune.combined
    if("integrated" %in% names(data_import@assays)){
	  	data_import@assays$integrated@counts=matrix(data=NA,nrow = 0,ncol = 0)
		data_import@assays$integrated@data=matrix(data=NA,nrow = 0,ncol = 0)
		data_import@assays$integrated@scale.data=matrix(data=NA,nrow = 0,ncol = 0)
	}
   	if("RNA" %in% names(data_import@assays)){
	  	data_import@assays$RNA@scale.data=matrix(data=NA,nrow = 0,ncol = 0)
		data_import@assays$RNA@data=matrix(data=NA,nrow = 0,ncol = 0)
		data_import@assays$RNA@counts=matrix(data=NA,nrow = 0,ncol = 0)
	}
   	
	if("RNA" %in% names(data_import@assays)){
	  	data_import@assays$SCT@scale.data=matrix(data=NA,nrow = 0,ncol = 0)
		data_import@assays$SCT@data=matrix(data=NA,nrow = 0,ncol = 0)
		data_import@assays$SCT@counts=matrix(data=NA,nrow = 0,ncol = 0)
	}

    saveRDS( data_import, paste0(orgin_dir, "/seurat.rds") )


    #out fst 
    cloud_dir_assays <- paste0(cloud_dir,"/assays")
	if(!file.exists(cloud_dir_assays)){
		dir.create(cloud_dir_assays)
	}
	if("SCT" %in% names(immune.combined@assays)){
		write_MM(immune.combined@assays$SCT@counts,paste0(cloud_dir_assays,"/SCT_counts.mtx"))
		# Matrix::writeMM(immune.combined@assays$SCT@counts,paste0(cloud_dir_assays,"/SCT_counts.mtx"))
	}
	write_MM(immune.combined@assays$RNA@counts,paste0(cloud_dir_assays,"/RNA_counts.mtx"))
	# Matrix::writeMM(immune.combined@assays$RNA@counts,paste0(cloud_dir_assays,"/RNA_counts.mtx"))
	immune.combined@assays$RNA@data %>% as.matrix() %>%t() %>% as.data.table() %>% tidyfst::export_fst(paste0(cloud_dir_assays,"/RNA_counts.fst"),compress=100)


	if("integrated" %in% names(immune.combined@assays)){
		immune.combined@assays$integrated@data %>% as.matrix() %>%t() %>% as.data.table() %>% tidyfst::export_fst(paste0(cloud_dir_assays,"/integrated_data.fst"),compress=100)
	}
	
	file.copy("/PERSONALBIO/work/singlecell/s00/software/script/1.source/forcloud/input","cloud_dir", overwrite = TRUE,recursive=T )

}


###monocle 2 拟时序分析
Idents(immune.combined)<- immune.combined$seurat_clusters


##singleR
singler_results_dir=paste(project_dir,"08_singleR_analysis",sep="/")
if(!file.exists(singler_results_dir)){
   dir.create(singler_results_dir)
}

if((opt$type == "hsa") || (opt$type == "mmu")){
    cell_anno_obj<-run_singleR_anno(immune.combined,type=opt$type,colors=colors)
}

##cell chat
DefaultAssay(immune.combined) <- "RNA"
cell_inter_dir=paste(project_dir,"07_cellchat_analysis",sep="/")
if(!file.exists(cell_inter_dir)){
   dir.create(cell_inter_dir)
}
cell_chat_obj<-run_cellchat(immune.combined,type=opt$type)

#monocle 2
trajectory_cluster_dir=paste(project_dir,"06_trajectory_analysis",sep="/")
if(!file.exists(trajectory_cluster_dir)){
   dir.create(trajectory_cluster_dir)
}
sample_name<-unique(immune.combined$sample)[1]
subset_data_for_monocle<-subset(immune.combined,sample==sample_name)
immune.combined_monocle <- run_trajectory(subset_data_for_monocle,colors=colors)
saveRDS(object= immune.combined_monocle,paste0(rds_dir,"/subset_data_for_monocle.rds"))
