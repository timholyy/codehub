opt=list()
type='hsa'
project_dir=project_dir
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
#常染色体
chr<-seqlevels(BSgenome.Hsapiens.UCSC.hg38)[1:24]

sample=read.table(sample_path,sep="\t",header=T)
sample_list=c(sample$sample)
sample_group=c(sample$group)

plan("multicore", workers = 4)
options(future.globals.maxSize = 1000000 * 1024^2) # for 50 Gb RAM


seurat_qc_dir=paste(output_dir,"03_QC_Filter",sep="/")

if(!file.exists(seurat_qc_dir)){
   dir.create(seurat_qc_dir)
}

#读入 cellranger数据
atac.ob=""
if(length(sample_list)>1){
  peaks.list=GRanges()
  lapply(sample_list,function(sample){
    sample_peaks <- read.table(
      file = paste(project_dir,"02_cellranger",sample,"filtered_peak_bc_matrix","peaks.bed",sep='/'),
      col.names = c("chr", "start", "end")
    )
    peaks.list<<-c(peaks.list,makeGRangesFromDataFrame(sample_peaks))
  })
  combined.peaks <- reduce(x = peaks.list)

  # Filter out bad peaks based on length
  peakwidths <- width(combined.peaks)
  combined.peaks <- combined.peaks[peakwidths  < 10000 & peakwidths > 20]
  combined.peaks <- combined.peaks[seqnames(combined.peaks)%in%chr]

  atac.list=lapply(sample_list,function(sample){
    metadata <- read.table(
      file = paste(project_dir,"02_cellranger",sample,"singlecell.csv",sep='/'),
      stringsAsFactors = FALSE,
      sep = ",",
      header = TRUE,
      row.names = 1
    )[-1, ] # remove the first row
    ####
    counts <- Read10X_h5(filename = paste(project_dir,"02_cellranger",sample,"filtered_peak_bc_matrix.h5",sep='/'))
    single.atac<-chrom_assay <- CreateChromatinAssay(
      counts = counts,
      sep = c(":", "-"),
      genome = readRDS("/PERSONALBIO/work/singlecell/s05/czscript/scATAC/1.Signac/script/reference/hg38.seqinfo.rds"),
      fragments = paste(project_dir,"02_cellranger",sample,"fragments.tsv.gz",sep='/'),
      min.cells = 10,
      min.features = 200
    )
    ##
    frags <- CreateFragmentObject(
      path = paste(project_dir,"02_cellranger",sample,"fragments.tsv.gz",sep='/'),
      cells = colnames(single.atac)
    )
    atac.counts <- FeatureMatrix(
      fragments = frags,
      features = combined.peaks,
      cells = colnames(single.atac)
    )
    atac_assay <- CreateChromatinAssay(atac.counts, fragments = frags)
    atac_ob <- CreateSeuratObject(atac_assay, assay = "peaks", meta.data=metadata)
    atac_ob$sample<-sample
    atac_ob
  })
  atac.ob <- merge(
    x = atac.list[[1]],
    y = atac.list[2:length(atac.list)],
    add.cell.ids = sample_list
  )
  for (i in (1:length(sample_list))) {
  groupinfo <- atac.ob@meta.data$sample
  groupinfo <- gsub(sample_list[i],sample_group[i],groupinfo)
  }
  atac.ob@meta.data$group <- groupinfo
}else{
  sample_peaks <- read.table(
        file = paste(project_dir,"02_cellranger",sample_list,"filtered_peak_bc_matrix","peaks.bed",sep='/'),
        col.names = c("chr", "start", "end")
      )
    combined.peaks<<-c(makeGRangesFromDataFrame(sample_peaks))
    peakwidths <- width(combined.peaks)
    combined.peaks <- combined.peaks[peakwidths  < 10000 & peakwidths > 20]
    combined.peaks <- combined.peaks[seqnames(combined.peaks)%in%chr]
    metadata <- read.table(
        file = paste(project_dir,"02_cellranger",sample_list,"singlecell.csv",sep='/'),
        stringsAsFactors = FALSE,
        sep = ",",
        header = TRUE,
        row.names = 1
      )[-1, ]
    counts <- Read10X_h5(filename = paste(project_dir,"02_cellranger",sample_list,"filtered_peak_bc_matrix.h5",sep='/'))
    single.atac<-chrom_assay <- CreateChromatinAssay(
        counts = counts,
        sep = c(":", "-"),
        genome = readRDS("/PERSONALBIO/work/singlecell/s05/czscript/scATAC/1.Signac/script/reference/hg38.seqinfo.rds"),
        fragments = paste(project_dir,"02_cellranger",sample_list,"fragments.tsv.gz",sep='/'),
        min.cells = 10,
        min.features = 200
      )
      
    frags <<- CreateFragmentObject(
        path = paste(project_dir,"02_cellranger",sample_list,"fragments.tsv.gz",sep='/'),
        cells = colnames(single.atac)
      )
    
    atac.counts <<- FeatureMatrix(fragments=frags,features = combined.peaks,cells = colnames(single.atac))
    atac_assay <<- CreateChromatinAssay(atac.counts, fragments = frags)
    atac_ob <<- CreateSeuratObject(atac_assay, assay = "peaks", meta.data=metadata)
    atac_ob$sample<-sample_list

    atac.ob <<- RenameCells(
    atac_ob,
    add.cell.id =sample_list)
    atac.ob
    group <- atac.ob@meta.data$sample
    group <- gsub(sample_list,sample_group,group)
    atac.ob@meta.data$group <- group
}
#save.image("xx.rdata")

pfm <- getMatrixSet(
  x = JASPAR2020,
  opts = list(collection = "CORE", species = '9606', all_versions = FALSE)
)
  
atac.ob <- AddMotifs(
  object = atac.ob,
  genome = BSgenome.Hsapiens.UCSC.hg38,
  pfm = pfm
)
# 加载 基因组注释信息
annotations <- readRDS("/PERSONALBIO/work/singlecell/s05/czscript/scATAC/1.Signac/script/reference/hg38.annotation.rds")
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "hg38"
Annotation(atac.ob) <- annotations
# compute nucleosome signal score per cell
atac.ob <- NucleosomeSignal(object = atac.ob)

# compute TSS enrichment score per cell
atac.ob <- TSSEnrichment(object = atac.ob, fast = FALSE)

# add blacklist ratio and fraction of reads in peaks
atac.ob$pct_reads_in_peaks <- atac.ob$peak_region_fragments / atac.ob$passed_filters * 100

atac.ob$blacklist_ratio <- FractionCountsInRegion(
  object = atac.ob, 
  assay = 'peaks',
  regions = blacklist_hg38
)



atac.ob$high.tss <- ifelse(atac.ob$TSS.enrichment > 2, 'High', 'Low')

TSSPlot(atac.ob, group.by = 'high.tss') + NoLegend()

ggsave(paste(seurat_qc_dir,"TSS_enrichment_score.pdf",sep="/"),width = 8,height = 7)
ggsave(paste(seurat_qc_dir,"TSS_enrichment_score.png",sep="/"),width = 8,height = 7)

atac.ob$nucleosome_group <- ifelse(atac.ob$nucleosome_signal > 4, 'NS > 4', 'NS < 4')

FragmentHistogram(object = atac.ob, group.by = 'nucleosome_group')

ggsave(paste(seurat_qc_dir,"nuleosomeSignal_fragmentLengthHistogram.pdf",sep="/"),width = 8,height = 7)
ggsave(paste(seurat_qc_dir,"nuleosomeSignal_fragmentLengthHistogram.png",sep="/"),width = 8,height = 7)


atac_raw<-VlnPlot(
    object = atac.ob,
    features = c('pct_reads_in_peaks', 'peak_region_fragments',
                 'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal'),
    pt.size = 0.1,
    ncol = 5
)


cell_num_raw=table(atac.ob$sample)


atac.ob <- subset(
  x = atac.ob,
  subset = peak_region_fragments > 1000 &
    peak_region_fragments < 20000 &
    pct_reads_in_peaks > 15 &
    blacklist_ratio < 0.05 &
    nucleosome_signal < 4 &
    TSS.enrichment > 2
)


atac_filter<-VlnPlot(
    object = atac.ob,
    features = c('pct_reads_in_peaks', 'peak_region_fragments',
                 'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal'),
    pt.size = 0.1,
    ncol = 5
)
cell_num_filter=table(atac.ob$sample)

atac_raw/atac_filter

ggsave(paste(seurat_qc_dir,"cells_qc_filter.pdf",sep="/"),width = 8,height = 7)
ggsave(paste(seurat_qc_dir,"cells_qc_filter.png",sep="/"),width = 8,height = 7)



filter_summary=cbind(cell_num_raw,cell_num_filter)
filter_summary=data.frame("cell_num_raw"=filter_summary[,1],"cell_num_filter"=filter_summary[,2])
filter_summary[nrow(filter_summary)+1,]=apply(filter_summary,2,sum)
rownames(filter_summary)[nrow(filter_summary)]="total"
filter_summary$percent=apply(filter_summary,1,function(x){round(x[2]*100/x[1],2)})

write.table(filter_summary,paste(seurat_qc_dir,"cells_filter_stat.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)


seurat_exp_cluster_dir=paste(output_dir,"04_Cluster",sep="/")
if(!file.exists(seurat_exp_cluster_dir)){
   dir.create(seurat_exp_cluster_dir)
}


atac.ob <- RunTFIDF(atac.ob)
atac.ob <- FindTopFeatures(atac.ob, min.cutoff = 'q0')
atac.ob <- RunSVD(atac.ob)

#DepthCor(atac.ob)
atac.ob <- RunUMAP(object = atac.ob, reduction = 'lsi', dims = 2:dimnumber)
atac.ob <- RunTSNE(object = atac.ob, reduction = 'lsi', dims = 2:dimnumber)
atac.ob <- FindNeighbors(object = atac.ob, reduction = 'lsi', dims = 2:dimnumber)
atac.ob <- FindClusters(object = atac.ob, verbose = FALSE,resolution = resolu, algorithm = 3)

p1 <- DimPlot(atac.ob, reduction = "umap", group.by = "sample")
p2 <- DimPlot(atac.ob, reduction = "umap", label = TRUE)
plot_grid(p1, p2)
ggsave(paste(seurat_exp_cluster_dir,"cluster_umap.pdf",sep="/"),width = 14,height = 7)
ggsave(paste(seurat_exp_cluster_dir,"cluster_umap.png",sep="/"),width = 14,height = 7)

p1 <- DimPlot(atac.ob, reduction = "tsne", group.by = "sample")
p2 <- DimPlot(atac.ob, reduction = "tsne", label = TRUE)
plot_grid(p1, p2)
ggsave(paste(seurat_exp_cluster_dir,"cluster_tsne.pdf",sep="/"),width = 14,height = 7)
ggsave(paste(seurat_exp_cluster_dir,"cluster_tsne.png",sep="/"),width = 14,height = 7)

cluster_number<-table(atac.ob$seurat_clusters)%>% reshape2::melt()
colors=hue_pal()(nrow(cluster_number))
cluster_number$Cluster <- as.factor(cluster_number$Var1)
ggplot(data=cluster_number,mapping=aes(x=Cluster,y=value,fill=Cluster))+
  geom_bar(stat="identity",width=0.5)+theme_classic()+ylab("Number")+
  geom_text(aes(label = value),size = 3,hjust = 0.5,vjust = -0.5, position = "stack") 

ggsave(paste(seurat_exp_cluster_dir,"cluster_number.pdf",sep="/"),width = 14,height = 7)
ggsave(paste(seurat_exp_cluster_dir,"cluster_number.png",sep="/"),width = 14,height = 7)


gene.activities <- GeneActivity(atac.ob)
# add the gene activity matrix to the Seurat object as a new assay and normalize it
atac.ob[['RNA']] <- CreateAssayObject(counts = gene.activities)
atac.ob <- NormalizeData(
  object = atac.ob,
  assay = 'RNA',
  normalization.method = 'LogNormalize',
  scale.factor = median(atac.ob$nCount_RNA)
)



DefaultAssay(atac.ob) <- 'peaks'
saveRDS(object=atac.ob,paste(seurat_exp_cluster_dir,"All_sample_combined.rds",sep="/"))



da_peaks <- FindAllMarkers(
  object = atac.ob,
   min.pct = 0.05,
  test.use = 'LR',
  latent.vars = 'peak_region_fragments',
  only.pos = T
)

colnames(da_peaks)[7]<-"peaks"
write.table(da_peaks,paste(seurat_exp_cluster_dir,"cluster_special_peaks.xls",sep="/"),sep="\t",quote=F,row.names=F,col.names=T)


peaks_number<-table(da_peaks$cluster)%>% reshape2::melt()
colors=hue_pal()(nrow(peaks_number))
peaks_number$Cluster <- as.factor(peaks_number$Var1)
ggplot(data=peaks_number,mapping=aes(x=Cluster,y=value,fill=Cluster))+
  geom_bar(stat="identity",width=0.5)+theme_classic()+ylab("Number")+
  geom_text(aes(label = value),size = 3,hjust = 0.5,vjust = -0.5, position = "stack") 

ggsave(paste(seurat_exp_cluster_dir,"marker_number.pdf",sep="/"),width = 14,height = 7)
ggsave(paste(seurat_exp_cluster_dir,"marker_number.png",sep="/"),width = 14,height = 7)


all_top4_peaks= da_peaks %>%  top_n(n = 4, wt = avg_log2FC)


 VlnPlot(
  object = atac.ob,
  features = all_top4_peaks$peaks,
  pt.size = 0.1,
  ncol=2
)

ggsave(paste(seurat_exp_cluster_dir,"allpeaks_top4_vilion.pdf",sep="/"),width = 20,height = 7)
ggsave(paste(seurat_exp_cluster_dir,"allpeaks_top4_vilion.png",sep="/"),width = 20,height = 7)


FeaturePlot(
  object = atac.ob,
  features = all_top4_peaks$peaks,
  pt.size = 0.1,
  ncol=2
)

ggsave(paste(seurat_exp_cluster_dir,"allpeaks_top4_cell_exp_distribution.pdf",sep="/"),width = 20,height = 7)
ggsave(paste(seurat_exp_cluster_dir,"allpeaks_top4_cell_exp_distribution.png",sep="/"),width = 20,height = 7)
#closest_genes <- ClosestFeature(atac.ob, regions = da_peaks$peaks)
for( clust_num in  unique(Idents(atac.ob))){
	cluster_dir=paste(seurat_exp_cluster_dir,paste("cluster",clust_num,sep="_"),sep="/")
	if(!file.exists(cluster_dir)){
	   dir.create(cluster_dir)
	}
        cluster_dir_enrich=paste(cluster_dir,"enrichment",sep="/")
        if(!file.exists(cluster_dir_enrich)){
		dir.create(cluster_dir_enrich)
	}
	cluster_peaks=subset(da_peaks,cluster==clust_num)
	write.table(cluster_peaks,paste(cluster_dir,paste("cluster",clust_num,"peaks.xls",sep="_"),sep="/"),sep="\t",quote=F,row.names=F,col.names=T)
  if(nrow(cluster_peaks)>1){
		cluster_peaks=cluster_peaks[apply(cluster_peaks,1,function(x){strsplit(x[7],"-")[[1]][1]})%in%seqlevels(Annotation(atac.ob)),]
	        
		closest_genes <- ClosestFeature(atac.ob, regions = cluster_peaks$peaks)
		write.table(closest_genes,paste(cluster_dir,paste("cluster",clust_num,"peaks_closetGene.xls",sep="_"),sep="/"),sep="\t",quote=F,row.names=F,col.names=T)
		genelist=closest_genes$gene_name
		enrichment(species=type,outDir=cluster_dir_enrich,geneList=genelist)
		top4_peaks=cluster_peaks %>%  top_n(n = 4, wt = avg_log2FC)
		VlnPlot(atac.ob, features = top4_peaks$peaks,pt.size = 0.1 ,ncol=2)

		ggsave(paste(cluster_dir,"top4_vilion.pdf",sep="/"),width =10,height = 7)
		ggsave(paste(cluster_dir,"top4_vilion.png",sep="/"),width =10,height = 7)

		FeaturePlot(atac.ob, features = top4_peaks$peaks, min.cutoff = "q9",ncol=2)
		ggsave(paste(cluster_dir,"top4_cell_exp_distribution.pdf",sep="/"),width = 20,height = 7)
		ggsave(paste(cluster_dir,"top4_cell_exp_distribution.png",sep="/"),width = 20,height = 7)

		CoveragePlot(
		   object = atac.ob,
		   region = cluster_peaks$peaks[1],
		   extend.upstream = 40000,
		   extend.downstream = 20000
		)
		ggsave(paste(cluster_dir,"topcoveragePlot.png",sep="/"),width =10,height = 7)
		ggsave(paste(cluster_dir,"topcoveragePlot.pdf",sep="/"),width =10,height = 7)

		enriched.motifs <- FindMotifs( object = atac.ob,features = cluster_peaks$peaks)
		write.table(enriched.motifs,paste(cluster_dir,paste("cluster",clust_num,"enriched.motifs.xls.xls",sep="_"),sep="/"),sep="\t",quote=F,row.names=F,col.names=T)
		MotifPlot( object = atac.ob,motifs = rownames(enriched.motifs)[1:4] )
		ggsave(paste(cluster_dir,"top4_enrichedMotif.pdf",sep="/"),width =10,height = 7)
		ggsave(paste(cluster_dir,"top4_enrichedMotif.png",sep="/"),width =10,height = 7)
	}
	
}

seurat_diff_cluster_dir=paste(output_dir,"05_DiffAnalysis_perCluster",sep="/")
if(!file.exists(seurat_diff_cluster_dir)){
   dir.create(seurat_diff_cluster_dir)
}
if (compare_group == "F"){
  print("no diff compare,this script is run end")
} else {
  sample_contrast=read.table(compare_group,sep="\t",header=T)
  for(x in 1:nrow(sample_contrast)){
  	compare=paste(sample_contrast[x,1],sample_contrast[x,2],sep="_vs_")
  	compare_dir=paste(seurat_diff_cluster_dir,compare,sep="/")
  	if(!file.exists(compare_dir)){
  	   dir.create(compare_dir)
  	}
  	for(sub_cluster in levels(atac.ob)){
       cp1=sample_contrast[x,1]
       cp2 = sample_contrast[x,2]
      sub.ob=subset(atac.ob,subset=seurat_clusters %in% sub_cluster)
      Idents(sub.ob) <- "group"
  		if (table(sub.ob$group)[1] < 3 || table(sub.ob$group)[2] < 3){
  			next;
  		}
  		cluster_compare_dir=paste(compare_dir,paste("cluster",sub_cluster,sep="_"),sep="/")
  		if(!file.exists(cluster_compare_dir)){
  		   dir.create(cluster_compare_dir)
  		}
      diff_dir_enrich=paste(cluster_compare_dir,"enrichment",sep="/")
      if(!file.exists(diff_dir_enrich)){
  		  dir.create(diff_dir_enrich)
  	  }
  
  
      diff_peaks <- FindMarkers(
        object = sub.ob,
        ident.1 = cp1,
        ident.2 = cp2,
        min.pct = 0.05,
        test.use = 'LR',
        latent.vars = 'peak_region_fragments',
      )
      Idents(sub.ob) <- "seurat_clusters"
      
      diff_peaks=subset(diff_peaks,p_val < 0.01)
      diff_peaks$peaks <- rownames(diff_peaks)
      write.table(diff_peaks,paste(cluster_compare_dir,"diff_peaks.xls",sep="/"),sep="\t",quote=F,row.names=F,col.names=T)
      if( nrow(diff_peaks)>1 ){
        diff_peaks=diff_peaks[apply(diff_peaks,1,function(x){strsplit(x[6],"-")[[1]][1]})%in%seqlevels(Annotation(atac.ob)),]
        closest_genes <- ClosestFeature(atac.ob, regions = diff_peaks$peaks)
        write.table(closest_genes,paste(cluster_compare_dir,"diff_peaks_closetGene.xls",sep="/"),sep="\t",quote=F,row.names=F,col.names=T)
        genelist=closest_genes$gene_name
        enrichment(species=type,outDir=diff_dir_enrich,geneList=genelist)
        top4_peaks=diff_peaks %>%  top_n(n = 4, wt = avg_log2FC)
        VlnPlot(atac.ob, features = top4_peaks$peaks,pt.size = 0.1 ,ncol=2)
  
        ggsave(paste(cluster_compare_dir,"top4_vilion.pdf",sep="/"),width =10,height = 7)
        ggsave(paste(cluster_compare_dir,"top4_vilion.png",sep="/"),width =10,height = 7)
  
        FeaturePlot(atac.ob, features = top4_peaks$peaks, min.cutoff = "q9",ncol=2)
        ggsave(paste(cluster_compare_dir,"top4_cell_exp_distribution.pdf",sep="/"),width = 20,height = 7)
        ggsave(paste(cluster_compare_dir,"top4_cell_exp_distribution.png",sep="/"),width = 20,height = 7)
  
        CoveragePlot(
          object = atac.ob,
          region = diff_peaks$peaks[1],
          extend.upstream = 40000,
          extend.downstream = 20000
        )
        ggsave(paste(cluster_compare_dir,"topcoveragePlot.png",sep="/"),width =10,height = 7)
        ggsave(paste(cluster_compare_dir,"topcoveragePlot.pdf",sep="/"),width =10,height = 7)
  
        enriched.motifs <- FindMotifs( object = atac.ob,features = diff_peaks$peaks)
        write.table(enriched.motifs,paste(cluster_compare_dir,"diff_enriched.motifs.xls",sep="/"),sep="\t",quote=F,row.names=F,col.names=T)
        MotifPlot( object = sub.ob,motifs = rownames(enriched.motifs)[1:4] )
        ggsave(paste(cluster_compare_dir,"top4_enrichedMotif.pdf",sep="/"),width =10,height = 7)
        ggsave(paste(cluster_compare_dir,"top4_enrichedMotif.png",sep="/"),width =10,height = 7)
}
}
}
}
print("run over diff compare,this script is run end")

