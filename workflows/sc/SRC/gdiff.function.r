#plot fig
library(dplyr)
groupDiffAuto <- function(seurat_obj,file_out,annocol,species,avg_log2FC){
    seurat_diff_cluster_dir=paste(file_out,"Diff_Group",sep = "/")
    #find different gene between sample for each cluster test
    Idents(seurat_obj)<- seurat_obj@meta.data[,annocol]
    if(!file.exists(seurat_diff_cluster_dir)){
        dir.create(seurat_diff_cluster_dir)
    }

    seurat_obj$cluster_sample <- paste(seurat_obj$group,paste("cluster",Idents(seurat_obj),sep="") , sep = "_")
    seurat_obj$celltype <- Idents(seurat_obj)
    Idents(seurat_obj) <- "cluster_sample"

    sample_cluster_avg=AverageExpression(seurat_obj,"RNA")$RNA
    write.table(sample_cluster_avg,paste(seurat_diff_cluster_dir,"sample_avgExpression_cluster.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
    cluster_sample=as.vector(unique(Idents(seurat_obj)))

    sample_group <- unique(seurat_obj$group)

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
                    for(sub_cluster in unique(seurat_obj$celltype)){
                        cp1=paste(unique(sample_group)[idx],paste("cluster",sub_cluster,sep=""),sep="_")
                        cp2=paste(unique(sample_group)[idx1],paste("cluster",sub_cluster,sep=""),sep="_")
                        if(!cp1 %in% cluster_sample || ! cp2 %in% cluster_sample){
                            next;
                        }
                        ncell1=CellsByIdentities(seurat_obj,cp1)
                        ncell2=CellsByIdentities(seurat_obj,cp2)
                        if (length(ncell1[[1]])<3 || length(ncell2[[1]])<3){
                            next;
                        }
          
                        cluster_compare_dir=paste(compare_dir,paste("cluster",sub_cluster,sep=""),sep="/")
                       if(!file.exists(cluster_compare_dir)){
                           dir.create(cluster_compare_dir)
                       }
                       upcluster_compare_dir_enrich=paste(cluster_compare_dir,"enrichment/up",sep="/")
                       downcluster_compare_dir_enrich=paste(cluster_compare_dir,"enrichment/down",sep="/")
                       if(!file.exists(upcluster_compare_dir_enrich)){dir.create(upcluster_compare_dir_enrich,recursive =TRUE)}
                       if(!file.exists(downcluster_compare_dir_enrich)){dir.create(downcluster_compare_dir_enrich,recursive =TRUE)}
                       diff.cluster=FindMarkers(seurat_obj, ident.1 = cp1, ident.2 = cp2, verbose = FALSE,min.pct = 0.10, logfc.threshold = avg_log2FC)
                       write.table(diff.cluster,paste(cluster_compare_dir,"diff_gene.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
                       sub_compare_cluster1=paste(unique(sample_group)[idx],paste("cluster",unique(seurat_obj$celltype),sep=""),sep="_")
                       sub_compare_cluster2=paste(unique(sample_group)[idx1],paste("cluster",unique(seurat_obj$celltype),sep=""),sep="_")
                       diff.cluster$gene=row.names(diff.cluster)
                     
                       diff.cluster=arrange(diff.cluster, desc(avg_log2FC)) 
                       top3_diff_gene=subset(diff.cluster,p_val<0.05)[,"gene"][1:3]
                       updiff.cluster<-subset(diff.cluster,p_val<0.05 & avg_log2FC>0.25)
                       head(updiff.cluster)
                       downdiff.cluster<-subset(diff.cluster,p_val<0.05 & avg_log2FC< -0.25)
                       head(downdiff.cluster)
                       updiff_genes=updiff.cluster$gene
                       downdiff_genes=downdiff.cluster$gene
                       print(downdiff_genes)
                       try(enrichment(species=species,outDir=upcluster_compare_dir_enrich,geneList=updiff_genes))
                       try(enrichment(species=species,outDir=downcluster_compare_dir_enrich,geneList=downdiff_genes))
                       plots <- VlnPlot(subset(seurat_obj,idents=c(cp1,cp2)), features = top3_diff_gene, split.by = "group", group.by = "celltype",pt.size = 0, combine = FALSE,idents = c(sub_compare_cluster1,sub_compare_cluster2))
                       CombinePlots(plots = plots, ncol = 1)
                       ggsave(paste(cluster_compare_dir,"top3_diffgene_exp_vilion.pdf",sep="/"),width = 8,height = 10)
                       ggsave(paste(cluster_compare_dir,"top3_diffgene_exp_vilion.png",sep="/"),width = 8,height = 10)
          
                       FeaturePlot(seurat_obj, features = top3_diff_gene, split.by = "group", max.cutoff = 3,  cols = c("grey", "red"))
                       ggsave(paste(cluster_compare_dir,"top3_diffgene_umap.pdf",sep="/"),width = 8,height = 7)
                       ggsave(paste(cluster_compare_dir,"top3_diffgene_umap.png",sep="/"),width = 8,height = 7)
        	}
      	   }
        }
      }
    }
#saveRDS(object = seurat_obj,file = paste0(file_out,"/sub.rds"))
}

groupDiffSpeci <- function(seurat_obj,file_out,annocol,cmpfile,species,avg_log2FC){
    cmpdf <- read.table(cmpfile,header=T,sep="\t",stringsAsFactors=FALSE, colClasses = c("character"))
    head(cmpdf)
    seurat_diff_cluster_dir=paste(file_out,"Diff_Group",sep = "/")
    #find different gene between sample for each cluster test
    Idents(seurat_obj)<- seurat_obj@meta.data[,annocol]
    if(!file.exists(seurat_diff_cluster_dir)){
        dir.create(seurat_diff_cluster_dir)
    }

    seurat_obj$cluster_sample <- paste(seurat_obj$group,paste("cluster",Idents(seurat_obj),sep="") , sep = "_")
    seurat_obj$celltype <- Idents(seurat_obj)
    Idents(seurat_obj) <- "cluster_sample"

    sample_cluster_avg=AverageExpression(seurat_obj,"RNA")$RNA
    write.table(sample_cluster_avg,paste(seurat_diff_cluster_dir,"sample_avgExpression_cluster.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
    cluster_sample=as.vector(unique(Idents(seurat_obj)))

    for(x in  c(1:nrow(cmpdf))){
        compare=paste(cmpdf[x,1],cmpdf[x,2],sep="_vs_")
        compare_dir=paste(seurat_diff_cluster_dir,compare,sep="/")
        if(!file.exists(compare_dir)){
            dir.create(compare_dir)
        }
        for(sub_cluster in unique(seurat_obj$celltype)){
            cp1=paste(cmpdf[x,1],paste("cluster",sub_cluster,sep=""),sep="_")
            cp2=paste(cmpdf[x,2],paste("cluster",sub_cluster,sep=""),sep="_")
            if(!cp1 %in% cluster_sample || ! cp2 %in% cluster_sample){
                next;
            }
            ncell1=CellsByIdentities(seurat_obj,cp1)
            ncell2=CellsByIdentities(seurat_obj,cp2)
            if (length(ncell1[[1]])<3 || length(ncell2[[1]])<3){
                next;
            }

            cluster_compare_dir=paste(compare_dir,paste("cluster",sub_cluster,sep=""),sep="/")
            if(!file.exists(cluster_compare_dir)){
                dir.create(cluster_compare_dir)
            }
            cluster_compare_dir_enrich=paste(cluster_compare_dir,"enrichment",sep="/")
            upcluster_compare_dir_enrich=paste(cluster_compare_dir,"enrichment/up",sep="/")
            downcluster_compare_dir_enrich=paste(cluster_compare_dir,"enrichment/down",sep="/")
            if(!file.exists(upcluster_compare_dir_enrich)){dir.create(upcluster_compare_dir_enrich,recursive =TRUE)}
            if(!file.exists(downcluster_compare_dir_enrich)){dir.create(downcluster_compare_dir_enrich,recursive =TRUE)}
            diff.cluster=FindMarkers(seurat_obj, ident.1 = cp1, ident.2 = cp2, verbose = FALSE,logfc.threshold=avg_log2FC)
            write.table(diff.cluster,paste(cluster_compare_dir,"diff_gene.xls",sep="/"),sep="\t",quote=F,row.names=T,col.names=NA)
            sub_compare_cluster1=paste(cmpdf[x,1],paste("cluster",unique(seurat_obj$celltype),sep=""),sep="_")
            sub_compare_cluster2=paste(cmpdf[x,2],paste("cluster",unique(seurat_obj$celltype),sep=""),sep="_")
            diff.cluster$gene=row.names(diff.cluster)

            diff.cluster=arrange(diff.cluster, desc(avg_log2FC))
            top3_diff_gene=diff.cluster$gene[1:3]
            updiff.cluster<-subset(diff.cluster,p_val<0.05 & avg_log2FC>0.25)
            head(updiff.cluster)
            downdiff.cluster<-subset(diff.cluster,p_val<0.05 & avg_log2FC< -0.25)
            head(downdiff.cluster)
            updiff_genes=updiff.cluster$gene
            downdiff_genes=downdiff.cluster$gene
            print(downdiff_genes)
            try(enrichment(species=species,outDir=upcluster_compare_dir_enrich,geneList=updiff_genes))
            try(enrichment(species=species,outDir=downcluster_compare_dir_enrich,geneList=downdiff_genes))

            plots <- VlnPlot(subset(seurat_obj,idents=c(cp1,cp2)), features = top3_diff_gene, split.by = "group", group.by = "celltype",pt.size = 0, combine = FALSE,idents = c(sub_compare_cluster1,sub_compare_cluster2))
            CombinePlots(plots = plots, ncol = 1)
            ggsave(paste(cluster_compare_dir,"top3_diffgene_exp_vilion.pdf",sep="/"),width = 8,height = 10)
            ggsave(paste(cluster_compare_dir,"top3_diffgene_exp_vilion.png",sep="/"),width = 8,height = 10)

            FeaturePlot(seurat_obj, features = top3_diff_gene, split.by = "group", max.cutoff = 3,  cols = c("grey", "red"))
            ggsave(paste(cluster_compare_dir,"top3_diffgene_umap.pdf",sep="/"),width = 8,height = 7)
            ggsave(paste(cluster_compare_dir,"top3_diffgene_umap.png",sep="/"),width = 8,height = 7)
        }
    }
#saveRDS(object = seurat_obj,file = paste0(file_out,"/sub.rds"))
}
