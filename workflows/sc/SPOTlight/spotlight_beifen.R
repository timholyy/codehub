library(Matrix)
library(data.table)
library(Seurat)
library(SeuratData)
library(dplyr)
library(SeuratData)
library(ggplot2)
library(cowplot)
library(dplyr)
library(gt)
library(SPOTlight)
library(igraph)
library(RColorBrewer)
library(Seurat)
library(SPOTlight)
library(ggsci)
source('/PERSONALBIO/work/singlecell/s04/proj_doing/Test/SPOTlight/source_beifen.R')
sc <- readRDS("/PERSONALBIO/work/singlecell/s05/Analysis/YF20223814/SPA2023082460_multianno/addanno/rename_seuratobj.rds")

run_spotlight = function(sc = sc){
    setwd('./')
    ST = list()
    spotlight_ls = list()
    nmf_mod = list()
    decon_mtrx = list()
    
    
    for (i in dir('/PERSONALBIO/work/singlecell/s05/Analysis/YF20223814_23.12/SPA202312780/SpacerangerOut/')){
        outdir=paste0('./',i,sep="")
        if(!file.exists(outdir)){
        dir.create(outdir)
        }
        
        ScOut=paste0('./','Sc_Out',sep="")
        if(!file.exists(ScOut)){
        dir.create(ScOut)
        }
        
        ST[[i]]<-Seurat::Load10X_Spatial(paste0("/PERSONALBIO/work/singlecell/s05/Analysis/YF20223814_23.12/SPA202312780/SpacerangerOut/" ,i,"/outs/"))
        
        plot1 <- VlnPlot(ST[[i]], features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
        plot2 <- SpatialFeaturePlot(ST[[i]], features = "nCount_Spatial") + theme(legend.position = "right")
        plot_grid(plot1, plot2)
        
        ggsave(paste0(outdir,"/",i,".nCount-Feature.pdf"),width =5, height = 5)
        ggsave(paste0(outdir,"/",i,".nCount-Feature.png"),width =5, height = 5,bg  = 'white') 
        
        sce = sc
        Seurat::Idents(object = sce) <- sce@meta.data$celltype
        DimPlot(sce)
        ggsave(paste0(ScOut,"/","umap.pdf"),width =5, height = 5)
        ggsave(paste0(ScOut,"/","umap.png"),width =5, height = 5,bg  = 'white')
        
        if(!file.exists(paste0(ScOut,'/','cluster_markers_all.csv'))){
        cluster_markers_all <- Seurat::FindAllMarkers(object = sce, 
                                              slot = "data",
                                              verbose = TRUE, 
                                              only.pos = TRUE)
        write.csv(cluster_markers_all,paste0(ScOut,'/','cluster_markers_all.csv'))
        }
        cluster_markers_all = read.csv(paste0(ScOut,'/','cluster_markers_all.csv'))
        
        spotlight_ls[[i]] <- spotlight_deconvolution(
          se_sc = sce,
          counts_spatial = ST[[i]]@assays$Spatial@counts,
          clust_vr = "celltype", # Variable in sc_seu containing the cell-type annotation
          cluster_markers = cluster_markers_all, # Dataframe with the marker genes
          cl_n = 100, # number of cells per cell type to use
          hvg = 3000, # Number of HVG to use
          ntop = NULL, # How many of the marker genes to use (by default all)
          transf = "uv", # Perform unit-variance scaling per cell and spot prior to factorzation and NLS
          method = "nsNMF", # Factorization method
          min_cont = 0 # Remove those cells contributing to a spot below a certain threshold 
          )
        spotlight = spotlight_ls[[i]]
        save(spotlight,file = paste0(outdir,'/','spotlight_ls.rda'))
        
        STrna= ST[[i]]
        save(STrna,file = paste0(outdir,'/','ST.rda'))
        
        nmf_mod[[i]] <- spotlight_ls[[i]][[1]]
        decon_mtrx[[i]] <- spotlight_ls[[i]][[2]]
        
        cell_types_all <- colnames(decon_mtrx[[i]])[which(colnames(decon_mtrx[[i]]) != "res_ss")]
        ST[[i]]@meta.data <- cbind(ST[[i]]@meta.data, decon_mtrx[[i]])
        
        write.csv(ST[[i]]@meta.data,file = paste0(outdir,'/',i,'.meta.csv'))
        
        sppath=paste0('./SpacerangerOut/',i,'/outs')
        
        spatial_scatterpie(se_obj = ST[[i]],
                              cell_types_all = cell_types_all,
                              img_path = paste0(sppath,"/spatial/tissue_lowres_image.png"),
                              pie_scale = .6)
        
        ggsave(paste0(outdir,"/",i,".scatterpie_all.pdf"),width =5, height = 5)
        ggsave(paste0(outdir,"/",i,".scatterpie_all.png"),width =5, height = 5,bg  = 'white')     
        
        for (cell in cell_types_all){
            spatial_scatterpie(se_obj = ST[[i]],
                                      cell_types_all = cell_types_all,
                                      img_path = paste0(sppath,"/spatial/tissue_lowres_image.png"),
                                      cell_types_interest = cell,
                                      pie_scale = 0.5)
            
        ggsave(paste0(outdir,"/",cell,".bin.pdf"),width =5, height = 5)
        ggsave(paste0(outdir,"/",cell,".bin.png"),width =5, height = 5,bg  = 'white') 
        }
        
        heat.colors(10, rev = TRUE)
        
        for (j in cell_types_all){
            SpatialFeaturePlot(ST[[i]],
                               features = j, 
                               pt.size.factor = 1,
                               alpha = c(0, .8)) + 
              ggplot2::scale_fill_gradientn(
                colours = c("#1E90FF",'#FFFF00'),
                limits = c(0, 0.3))
            ggsave(paste0(outdir,"/",j,".FeaturePlot.pdf"),width =5, height = 5)
            ggsave(paste0(outdir,"/",j,".FeaturePlot.png"),width =5, height = 5,bg  = 'white') 
            } 
        

#########################################################
        ### plot gene expr
        GeneOut=paste0('./',i,'/','marker_output',sep="")
        if(!file.exists(GeneOut)){
        dir.create(GeneOut)
        }
        top5 <- cluster_markers_all %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
        for ( name in unique(top5$cluster)){
        varname = paste0(name,'_marker')
        gene = top5[top5$cluster == name,]$gene
        assign(varname, gene)  }
        
        
        
         for (cell in unique(cluster_markers_all$cluster)){
             varname =  intersect(get0(paste0(cell,'_marker')),rownames(ST[[i]]@assays$Spatial@data))
             
              for(gene in varname){
                    p1 <- SpatialFeaturePlot(ST[[i]], features = c(gene), pt.size.factor = 1.6,crop = TRUE)+
                                theme(legend.position = "right") + coord_cartesian()
                    ggsave(p1,file=paste0(GeneOut,'/',cell,'_',gene,".png"))
                    ggsave(p1,file=paste0(GeneOut,'/',cell,'_',gene,".pdf"))
                    }    

         }
###############################################################        

        
    }
}



run_spotlight(sc = sc)