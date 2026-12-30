library(dplyr)
library(Seurat)
library(cowplot)
library(ggplot2)
library(reshape2)
library("optparse")

options(bitmapType='cairo')

option_list <- list(
        make_option(c("-w", "--workdir"), help="script work directory ,defualt is run directory " ),
        make_option(c("-a", "--aggr"), help="cellranger aggr output directory, default 02_Cellranger/aggr"),
	make_option(c("-s", "--aggr_csv"), help="csv file list sample information,also used when run cellrange aggr, default 02_Cellranger/all.csv"),
        make_option(c("-c", "--contrast"), help="compare group used when different expresion between sample/group, default pairwise "),

	make_option(c("-m", "--mt"), help="mt gene pattern , default %default",default="^mt"),
	make_option(c("-f", "--mt_cutoff"),type="integer", help="mt percent filter cutfoff , default %default",default="10"),

	make_option(c("-p", "--npc"),type="integer", help="number of dim used in pca  , default %default",default=30),

	make_option(c("-v", "--verbose"), help="Shown more processing information , default %default",default="False")

)
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)


if(! is.null(opt$workdir)){
  print(paste("change R work directory to ",opt$workdir,sep=""))
  setwd(opt$workdir)
 }
project_dir=getwd()


#read sample information matrix
#if more than one sample, should give the list csv used in cellranger aggr
cellranger_csv=paste(project_dir,"02_Cellranger","all.csv",sep="/")
if(! is.null(opt$aggr_csv)){
  print(paste("set aggr_csv to ",opt$aggr_csv,sep=""))
  cellranger_csv=opt$aggr_csv
 }

sample_list=read.csv(cellranger_csv,stringsAsFactors =F)

if(nrow(sample_list) < 2){
  stop("this pipline need at least 2 sample\n")
}

#import DE contrast information
if(! is.null(opt$contrast)){
  print(paste("get compare contrast file ",opt$contrast,sep=""))
  sample_contrast=read.table(opt$contrast)
 }else{
#sample_contrast=switch(EXPR=as.character(nrow(sample_list)),"2"=combn(sample_list[,1],2), t(combn(sample_list[,1],2)))
 sample_contrast=t(combn(sample_list[,1],2))
 }


#import 10x count matrix
cellrange_aggr_dir=paste(project_dir,"02_Cellranger","aggr",sep="/")

if(!is.null(opt$aggr)){
  cellrange_aggr_dir=opt$aggr
}

single.data <- Read10X(data.dir = paste(cellrange_aggr_dir,"outs/filtered_feature_bc_matrix",sep="/"))
single.ob <- CreateSeuratObject(counts = single.data, project = "single", min.cells = 3, min.features = 200)
single.ob$sample=sample_list[gsub(".+-","",colnames(single.ob),perl=T),1]

cell_num_raw=table(single.ob$sample)
##QC ,filter low Q cell 

seurat_qc_dir=paste(project_dir,"03_QC_Filter",sep="/")
if(!file.exists(seurat_qc_dir)){
   dir.create(seurat_qc_dir)
}


single.ob[["percent.mt"]] <- PercentageFeatureSet(single.ob, pattern = opt$mt)
cellqc.raw=VlnPlot(single.ob, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3,pt.size = 0.1,group.by="sample")
single.ob <- subset(single.ob, subset = nFeature_RNA > 400 & nFeature_RNA < 0.9*max(single.ob$nFeature_RNA) & percent.mt < opt$mt_cutoff)
cellqc.filter=VlnPlot(single.ob, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3,pt.size = 0.1,group.by="sample")

plot_grid(cellqc.raw,cellqc.filter,nrow=2)
ggsave(paste(seurat_qc_dir,"cells_qc_filter.pdf",sep="/"),width = 8,height = 7)
ggsave(paste(seurat_qc_dir,"cells_qc_filter.png",sep="/"),width = 8,height = 7)

cell_num_filter=table(single.ob$sample)

filter_summary=cbind(cell_num_raw,cell_num_filter)
filter_summary=data.frame("cell_num_raw"=filter_summary[,1],"cell_num_filter"=filter_summary[,2])
filter_summary[nrow(filter_summary)+1,]=apply(filter_summary,2,sum)
rownames(filter_summary)[nrow(filter_summary)]="total"
filter_summary$percent=apply(filter_summary,1,function(x){round(x[2]*100/x[1],2)})

write.table(filter_summary,paste(seurat_qc_dir,"cells_filter_stat.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)

#for more than one sample
#split data by sample
ifnb.list <- SplitObject(single.ob, split.by = "sample")
names(ifnb.list)=sample_list[,1]

ifnb.list <- lapply(X = ifnb.list, FUN = function(x) {
	x <- NormalizeData(x)
	x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

#integrat sample object
immune.anchors <- FindIntegrationAnchors(object.list = ifnb.list, dims = 1:20)
immune.combined <- IntegrateData(anchorset = immune.anchors, dims = 1:20)



seurat_exp_cluster_dir=paste(project_dir,"04_Cluster",sep="/")
if(!file.exists(seurat_exp_cluster_dir)){
   dir.create(seurat_exp_cluster_dir)
}

write.table(immune.combined[["RNA"]]@data,paste(seurat_exp_cluster_dir,"cells_logNormalize_expression.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)

write.table(immune.combined[["RNA"]]@counts,paste(seurat_exp_cluster_dir,"cells_GeneCounts.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)

#run scale pca cluster and umap 
DefaultAssay(immune.combined) <- "integrated"
immune.combined <- ScaleData(immune.combined, verbose = FALSE)
immune.combined <- RunPCA(immune.combined, npcs = opt$npc, verbose = FALSE)
immune.combined <- RunUMAP(immune.combined, reduction = "pca", dims = 1:opt$npc)
immune.combined <- FindNeighbors(immune.combined, reduction = "pca", dims = 1:opt$npc)
immune.combined <- FindClusters(immune.combined, resolution = 0.5)

cluster_summary=dcast(as.data.frame(table(data.frame("cluster"=Idents(immune.combined),"sample"=immune.combined$sample))),sample~cluster)
write.table(cluster_summary,paste(seurat_exp_cluster_dir,"cluster_summary.xls",sep="/"),sep="\t",quote=F,row.names=F,col.names=T)



p1 <- DimPlot(immune.combined, reduction = "umap", group.by = "sample")
p2 <- DimPlot(immune.combined, reduction = "umap", label = TRUE)
plot_grid(p1, p2)
ggsave(paste(seurat_exp_cluster_dir,"cluster_umap.pdf",sep="/"),width = 14,height = 7)
ggsave(paste(seurat_exp_cluster_dir,"cluster_umap.png",sep="/"),width = 14,height = 7)

DimPlot(immune.combined, reduction = "umap", split.by = "sample")
ggsave(paste(seurat_exp_cluster_dir,"cluster_umap_eachsample.pdf",sep="/"),width = 14,height = 7)
ggsave(paste(seurat_exp_cluster_dir,"cluster_umap_eachsample.png",sep="/"),width = 14,height = 7)


avg_per_cluster=AverageExpression(immune.combined,"RNA")$RNA
colnames(avg_per_cluster)=gsub("RNA.","",colnames(avg_per_cluster),perl=T)
write.table(avg_per_cluster,paste(seurat_exp_cluster_dir,"avgExpression_cluster.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)


#find marker
DefaultAssay(immune.combined) <- "RNA"
immune.combined <- ScaleData(immune.combined, verbose = FALSE)

markers <- FindAllMarkers(immune.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(markers,paste(seurat_exp_cluster_dir,"all_markers.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)

save.image("project.rbs")


all_top10_markers=markers %>%  top_n(n = 10, wt = avg_logFC)
VlnPlot(immune.combined, features = all_top10_markers$gene,pt.size = 0.1 ,ncol=5)

ggsave(paste(seurat_exp_cluster_dir,"allmarkers_top10_vilion.pdf",sep="/"),width = 20,height = 7)
ggsave(paste(seurat_exp_cluster_dir,"allmarkers_top10_vilion.png",sep="/"),width = 20,height = 7)

FeaturePlot(immune.combined, features = all_top10_markers$gene, min.cutoff = "q9",ncol=5)
ggsave(paste(seurat_exp_cluster_dir,"allmarkers_top10_cell_exp_distribution.pdf",sep="/"),width = 20,height = 7)
ggsave(paste(seurat_exp_cluster_dir,"allmarkers_top10_cell_exp_distribution.png",sep="/"),width = 20,height = 7)

DotPlot(immune.combined, features = rev(unique(all_top10_markers$gene)), cols = c("blue", "red","green"), dot.scale = 8,split.by = "sample") + RotatedAxis()

ggsave(paste(seurat_exp_cluster_dir,"allmarkers_top10_exp_pct.pdf",sep="/"),width = 15,height = 15)
ggsave(paste(seurat_exp_cluster_dir,"allmarkers_top10_exp_pct.png",sep="/"),width = 15,height = 15)



cluster_top10_markers=markers %>% group_by(cluster)%>% top_n(n = 10, wt = avg_logFC)
immune.combined <- ScaleData(immune.combined, verbose = FALSE)
DoHeatmap(immune.combined, features = rev(unique(cluster_top10_markers$gene))) + NoLegend()

ggsave(paste(seurat_exp_cluster_dir,"all_cluster_markers_heatmap.pdf",sep="/"),width = 20,height = 14)
ggsave(paste(seurat_exp_cluster_dir,"all_cluster_markers_heatmap.png",sep="/"),width = 20,height = 14)

for( clust_num in  unique(Idents(immune.combined))){
	cluster_dir=paste(seurat_exp_cluster_dir,paste("cluster",clust_num,sep="_"),sep="/")
	if(!file.exists(cluster_dir)){
	   dir.create(cluster_dir)
	}
	cluster_markers=subset(markers,cluster==clust_num)
	write.table(cluster_markers,paste(cluster_dir,paste("cluster",clust_num,"markers.xls",sep="_"),sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
	top10_markers=cluster_markers %>%  top_n(n = 10, wt = avg_logFC)
	VlnPlot(immune.combined, features = top10_markers$gene,pt.size = 0.1 ,ncol=5)

	ggsave(paste(cluster_dir,"top10_vilion.pdf",sep="/"),width =20,height = 7)
	ggsave(paste(cluster_dir,"top10_vilion.png",sep="/"),width =20,height = 7)

	FeaturePlot(immune.combined, features = top10_markers$gene, min.cutoff = "q9",ncol=5)
	ggsave(paste(cluster_dir,"top10_cell_exp_distribution.pdf",sep="/"),width = 20,height = 7)
	ggsave(paste(cluster_dir,"top10_cell_exp_distribution.png",sep="/"),width = 20,height = 7)

	DotPlot(immune.combined, features = rev(unique(top10_markers$gene)), cols = c("blue", "red","green"), dot.scale = 8,split.by = "sample") + RotatedAxis()

	ggsave(paste(cluster_dir,"top10_exp_pct.pdf",sep="/"),width = 15,height =15)
	ggsave(paste(cluster_dir,"top10_exp_pct.png",sep="/"),width = 15,height =15)
	
}




#find different gene between sample for each cluster
seurat_diff_cluster_dir=paste(project_dir,"05_DiffAnalysis_perCluster",sep="/")
if(!file.exists(seurat_diff_cluster_dir)){
   dir.create(seurat_diff_cluster_dir)
}


immune.combined$cluster_sample <- paste(immune.combined$sample,paste("cluster",Idents(immune.combined),sep="") , sep = "_")
immune.combined$celltype <- Idents(immune.combined)
Idents(immune.combined) <- "cluster_sample"

sample_cluster_avg=AverageExpression(immune.combined,"RNA")$RNA
write.table(sample_cluster_avg,paste(seurat_diff_cluster_dir,"sample_avgExpression_cluster.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)


cluster_sample=as.vector(unique(Idents(immune.combined)))
for(x in 1:nrow(sample_contrast)){

	compare=paste(sample_contrast[x,1],sample_contrast[x,2],sep="_vs_")
	compare_dir=paste(seurat_diff_cluster_dir,compare,sep="/")
	if(!file.exists(compare_dir)){
	   dir.create(compare_dir)
	}
	for(sub_cluster in unique(immune.combined$celltype)){
		cp1=paste(sample_contrast[x,2],paste("cluster",sub_cluster,sep=""),sep="_")
		cp2=paste(sample_contrast[x,1],paste("cluster",sub_cluster,sep=""),sep="_")
		if(!cp1 %in% cluster_sample || ! cp2 %in% cluster_sample){
			next;
		}
		cluster_compare_dir=paste(compare_dir,paste("cluster",sub_cluster,sep=""),sep="/")
		if(!file.exists(cluster_compare_dir)){
		   dir.create(cluster_compare_dir)
		}
		ncell1=CellsByIdentities(immune.combined,cp1)
		ncell2=CellsByIdentities(immune.combined,cp2)

		if (length(ncell1[[1]])<3 || length(ncell2[[1]])<3){
			next;
		}

		diff.cluster=FindMarkers(immune.combined, ident.1 = cp1, ident.2 = cp2, verbose = FALSE)
		write.table(diff.cluster,paste(cluster_compare_dir,"diff_gene.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
		sub_compare_cluster1=paste(sample_contrast[x,1],paste("cluster",unique(immune.combined$celltype),sep=""),sep="_")
		sub_compare_cluster2=paste(sample_contrast[x,2],paste("cluster",unique(immune.combined$celltype),sep=""),sep="_")
		diff.cluster$gene=row.names(diff.cluster)

		top3_diff_gene=diff.cluster$gene[1:3]
		plots <- VlnPlot(immune.combined, features = top3_diff_gene, split.by = "sample", group.by = "celltype",pt.size = 0, combine = FALSE,idents = c(sub_compare_cluster1,sub_compare_cluster2))
		CombinePlots(plots = plots, ncol = 1)
		ggsave(paste(cluster_compare_dir,"top3_diffgene_exp_vilion.pdf",sep="/"),width = 8,height = 7)
		ggsave(paste(cluster_compare_dir,"top3_diffgene_exp_vilion.png",sep="/"),width = 8,height = 7)

		FeaturePlot(immune.combined, features = top3_diff_gene, split.by = "sample", max.cutoff = 3,  cols = c("grey", "red"))
		ggsave(paste(cluster_compare_dir,"top3_diffgene_umap.pdf",sep="/"),width = 8,height = 7)
		ggsave(paste(cluster_compare_dir,"top3_diffgene_umap.png",sep="/"),width = 8,height = 7)
		
	}


}



