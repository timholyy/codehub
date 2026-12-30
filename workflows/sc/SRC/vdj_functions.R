ctype=ctype
combined=combinedT
vdjdir=outdir

PlotCloneT <- function(ctype, combined, vdjdir) {
    outdir <- paste0(vdjdir, "/", "01.Quantify.Clonotypes", sep = "")
    if (!file.exists(outdir)) {
        dir.create(outdir)
    }
    quantContig(combined, cloneCall = ctype, scale = F) + scale_fill_manual(values = cols) +
    theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))
    ggsave(file = paste0(outdir, "/", ctype, ".number.of.clonotype.pdf"))
    ggsave(file = paste0(outdir, "/", ctype, ".number.of.clonotype.png"))

    quantContig(combined, cloneCall = ctype, scale = T) + scale_fill_manual(values = cols)+
    theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1)) 
    ggsave(file = paste0(outdir, "/", ctype, ".percent.of.clonotype.pdf"))
    ggsave(file = paste0(outdir, "/", ctype, ".percent.of.clonotype.png"))

    saveRDS(combined, file = paste0(outdir, "/", "combined.rds"))
    quantContig_output <- quantContig(combined,
        cloneCall = ctype,
        scale = T, exportTable = T
    )
    write.csv(quantContig_output, file = paste0(outdir, "/", "quantContig_output.csv"))
    # 02.Clonotype.Abundance
    outdir <- paste0(vdjdir, "/", "02.Clonotype.Abundance", sep = "")
    if (!file.exists(outdir)) {
        dir.create(outdir)
    }

    abundanceContig(combined, cloneCall = ctype, scale = F) + scale_color_manual(values = cols)
    ggsave(file = paste0(outdir, "/", ctype, ".abundance.of.clonotype.pdf"))
    ggsave(file = paste0(outdir, "/", ctype, ".abundance.of.clonotype.png"))

    # 03.Clonotypes.Length
    outdir <- paste0(vdjdir, "/", "03.Clonotypes.Length", sep = "")
    if (!file.exists(outdir)) {
        dir.create(outdir)
    }
    lengthContig(combined, cloneCall = ctype, chain = "both") + scale_fill_manual(values = cols)
    ggsave(file = paste0(outdir, "/", ctype, ".length.of.both.contig.pdf"), width = 9)
    ggsave(file = paste0(outdir, "/", ctype, ".length.of.both.contig.png"), width = 9)

    lengthContig(combined, cloneCall = ctype, chain = "TRA") + scale_fill_manual(values = cols)
    ggsave(file = paste0(outdir, "/", ctype, ".length.of.TRA.contig.pdf"), width = 9)
    ggsave(file = paste0(outdir, "/", ctype, ".length.of.TRA.contig.png"), width = 9)
    lengthContig(combined, cloneCall = ctype, chain = "TRB") + scale_fill_manual(values = cols)
    ggsave(file = paste0(outdir, "/", ctype, ".length.of.TRB.contig.pdf"), width = 9)
    ggsave(file = paste0(outdir, "/", ctype, ".length.of.TRB.contig.png"), width = 9)

    # 04.Clonotypes.Compare
    outdir <- paste0(vdjdir, "/", "04.Clonotypes.Compare", sep = "")
    if (!file.exists(outdir)) {
        dir.create(outdir)
    }
    compareClonotypes(combined,
        numbers = 5, samples = names(combined),
        cloneCall = ctype, graph = "alluvial"
    ) + scale_fill_manual(values = cols)
    ggsave(file = paste0(outdir, "/", ctype, ".dynamics.of.top5.contig.pdf"),width=20,height=10)
    ggsave(file = paste0(outdir, "/", ctype, ".dynamics.of.top5.contig.png"),width=20,height=10)
    df <- compareClonotypes(combined, numbers = 5, samples = names(combined), cloneCall = ctype, graph = "alluvial", exportTable = TRUE)
    write.table(df, file = paste0(outdir, "/", ctype, ".dynamics.of.top5.contig.csv"), sep = ",", quote = FALSE)

    # 05.Visualize.Gene.Usage
    outdir <- paste0(vdjdir, "/", "05.Visualize.Gene.Usage", sep = "")
    if (!file.exists(outdir)) {
        dir.create(outdir)
    }
    for (i in c("TRA", "TRB")) {
        vizGenes(combined,
            gene = "V",
            chain = i,
            plot = "bar",
            order = "variance",
            scale = TRUE
        )
        ggsave(file = paste0(outdir, "/", i, ".Gene.Usage.pdf"))
        ggsave(file = paste0(outdir, "/", i, ".Gene.Usage.png"))
    }
    for (i in c("TRA", "TRB")) {
        for (j in seq(1:length(combined))) {
            vizGenes(combined[j],
                gene = "V",
                chain = i,
                y.axis = "J",
                plot = "heatmap",
                scale = TRUE,
                order = "gene"
            ) + scale_fill_gradient(low = "blue", high = "red")
            ggsave(file = paste0(outdir, "/", i, ".", names(combined[j]), ".heatmap.pdf"), width = 6, height = 5)
            ggsave(file = paste0(outdir, "/", i, ".", names(combined[j]), ".heatmap.png"), width = 6, height = 5)
        }
    }

    # 06.Clonal.Space.Homeostasis
    outdir <- paste0(vdjdir, "/", "06.Clonal.Space.Homeostasis", sep = "")
    if (!file.exists(outdir)) {
        dir.create(outdir)
    }

    clonalHomeostasis(combined,
        cloneCall = ctype,
        cloneTypes = c(
            Rare = 1e-04,
            Small = 0.001,
            Medium = 0.01,
            Large = 0.1,
            Hyperexpanded = 1
        )
    ) + scale_fill_manual(values = cols)+theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))+
    theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))
    ggsave(file = paste0(outdir, "/", ctype, ".relative.abundance.pdf"))
    ggsave(file = paste0(outdir, "/", ctype, ".relative.abundance.png"))

    clonalProportion(combined, cloneCall = ctype) + scale_fill_manual(values = cols)+
    theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))
    ggsave(file = paste0(outdir, "/", ctype, ".clonal.indices.pdf"))
    ggsave(file = paste0(outdir, "/", ctype, ".clonal.indices.png"))


    # 07.Diversity.Analysis
    outdir <- paste0(vdjdir, "/", "07.Diversity.Analysis", sep = "")
    if (!file.exists(outdir)) {
        dir.create(outdir)
    }
    clonalDiversity(combined,
        cloneCall = "gene",
        group.by = "sample",
        x.axis = "ID",
        n.boots = 100
    ) + scale_color_manual(values = cols)+
    theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))
    ggsave(file = paste0(outdir, "/", "Diversity.pdf"),width=9,height=6)
    ggsave(file = paste0(outdir, "/", "Diversity.png"),width=9,height=6)

    # Making combined contig data
    #  x <- contig_list
    #  combined <- combineTCR(x, rep(c("PX", "PY", "PZ"), each=2), 
    #  rep(c("P", "T"), 3), cells ="T-AB")
    #  scatterClonotype(combined, x.axis = "PY_P", y.axis = "PY_T",
    #  graph = "proportion")

    scatterClonotype(combined,
        cloneCall = 'gene',
        x.axis = c(names(combined)[1]),
        y.axis = c('Normal7_Normal'),
        # dot.size = "total",
        graph = "proportion"
    ) + scale_color_manual(values = cols)

    ggsave(file = paste0(outdir, "/", "scatter.pdf"), width = 9)
    ggsave(file = paste0(outdir, "/", "scatter.png"), width = 9)
}

########################
#BCR plot function
#######################
PlotCloneB <- function(ctype,combined,vdjdir){
    outdir=paste0(vdjdir,'/','01.Quantify.Clonotypes',sep="")
    if(!file.exists(outdir)){
        dir.create(outdir)
    }
    quantContig(combined, cloneCall=ctype, scale = F) + scale_fill_manual(values=cols)+
    theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))
    ggsave(file=paste0(outdir,'/',ctype,".number.of.clonotype.pdf"))
    ggsave(file=paste0(outdir,'/',ctype,".number.of.clonotype.png"))

    quantContig(combined, cloneCall=ctype, scale = T) + scale_fill_manual(values=cols)+
    theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))
    ggsave(file=paste0(outdir,'/',ctype,".percent.of.clonotype.pdf"))
    ggsave(file=paste0(outdir,'/',ctype,".percent.of.clonotype.png"))

    saveRDS(combined,file = paste0(outdir,'/','combined.rds'))
    quantContig_output <- quantContig(combined, cloneCall=ctype,
                            scale = T, exportTable = T)
    write.csv(quantContig_output,file = paste0(outdir,'/','quantContig_output.csv'))
    #02.Clonotype.Abundance
    outdir=paste0(vdjdir,'/','02.Clonotype.Abundance',sep="")
    if(!file.exists(outdir)){
        dir.create(outdir)
    }

    abundanceContig(combined, cloneCall = ctype, scale = F) + scale_color_manual(values = cols)
    ggsave(file=paste0(outdir,'/',ctype,".abundance.of.clonotype.pdf"))
    ggsave(file=paste0(outdir,'/',ctype,".abundance.of.clonotype.png"))

    #03.Clonotypes.Length
    outdir=paste0(vdjdir,'/','03.Clonotypes.Length',sep="")
    if(!file.exists(outdir)){
        dir.create(outdir)
    }
    lengthContig(combined, cloneCall=ctype, chain = "both") + scale_fill_manual(values=cols)
    ggsave(file=paste0(outdir,'/',ctype,".length.of.both.contig.pdf"))
    ggsave(file=paste0(outdir,'/',ctype,".length.of.both.contig.png"))

    lengthContig(combined, cloneCall=ctype, chain = "IGH") + scale_fill_manual(values=cols)
    ggsave(file=paste0(outdir,'/',ctype,".length.of.IGH.contig.pdf"))
    ggsave(file=paste0(outdir,'/',ctype,".length.of.IGH.contig.png"))
    lengthContig(combined, cloneCall=ctype, chain = "IGL") + scale_fill_manual(values=cols)
    ggsave(file=paste0(outdir,'/',ctype,".length.of.IGL.contig.pdf"))
    ggsave(file=paste0(outdir,'/',ctype,".length.of.IGL.contig.png"))

    #04.Clonotypes.Compare
    outdir=paste0(vdjdir,'/','04.Clonotypes.Compare',sep="")
    if(!file.exists(outdir)){
        dir.create(outdir)
    }
    compareClonotypes(combined, numbers = 5, samples=names(combined),
                       cloneCall=ctype, graph = "alluvial")+ scale_fill_manual(values=cols)+
    theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))
    ggsave(file=paste0(outdir,'/',ctype,".dynamics.of.top5.contig.pdf"),width=16,height=9)
    ggsave(file=paste0(outdir,'/',ctype,".dynamics.of.top5.contig.png"),width=16,height=9)

     #05.Visualize.Gene.Usage
    outdir=paste0(vdjdir,'/','05.Visualize.Gene.Usage',sep="")
    if(!file.exists(outdir)){
        dir.create(outdir)
    }
    for (i in c("IGH", "IGL")){
        vizGenes(combined, gene = "V",
         chain = i,
         plot = "bar",
         order = "variance",
         scale = TRUE)
        ggsave(file=paste0(outdir,'/',i,".Gene.Usage.pdf"))
        ggsave(file=paste0(outdir,'/',i,".Gene.Usage.png"))
    }
    for (i in c("IGH", "IGL")){
        for (j in seq(1:length(combined))) {
            vizGenes(combined[j],
             gene = "V",
             chain = i,
             y.axis = "J",
             plot = "heatmap",
             scale = TRUE,
             order = "gene")  + scale_fill_gradient(low = "blue", high = "red")
            ggsave(file=paste0(outdir,'/',i,'.',names(combined[j]),".heatmap.pdf"))
            ggsave(file=paste0(outdir,'/',i,'.',names(combined[j]),".heatmap.png"))
        }
    }

    #06.Clonal.Space.Homeostasis
    outdir=paste0(vdjdir,'/','06.Clonal.Space.Homeostasis',sep="")
    if(!file.exists(outdir)){
        dir.create(outdir)
    }

    clonalHomeostasis(combined, cloneCall = ctype,
                  cloneTypes = c(Rare = 1e-04,
                                 Small = 0.001,
                                 Medium = 0.01,
                                 Large = 0.1,
                                 Hyperexpanded = 1))+  scale_fill_manual(values=cols)+
                                 theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))
    ggsave(file=paste0(outdir,'/',ctype,".relative.abundance.pdf"))
    ggsave(file=paste0(outdir,'/',ctype,".relative.abundance.png"))

    clonalProportion(combined, cloneCall = ctype)+  scale_fill_manual(values=cols)+
    theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))
    ggsave(file=paste0(outdir,'/',ctype,".clonal.indices.pdf"))
    ggsave(file=paste0(outdir,'/',ctype,".clonal.indices.png"))


    #07.Diversity.Analysis
    outdir=paste0(vdjdir,'/','07.Diversity.Analysis',sep="")
    if(!file.exists(outdir)){
        dir.create(outdir)
    }
    clonalDiversity(combined,
                cloneCall = "gene",
                group.by = "sample",
                x.axis = "ID",
                n.boots = 100) + scale_color_manual(values = cols)+
                theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))
    ggsave(file=paste0(outdir,'/',"Diversity.pdf"))
    ggsave(file=paste0(outdir,'/',"Diversity.png"))

    scatterClonotype(combined,
                 cloneCall =ctype,
                 x.axis = names(combined)[1],
                 y.axis = names(combined)[2],
                 dot.size = "total",
                 graph = "proportion") + scale_color_manual(values = cols)+
                 theme(axis.text.x = element_text(angle=90, hjust=1, vjust=1))

    ggsave(file=paste0(outdir,'/',"scatter.pdf"))
    ggsave(file=paste0(outdir,'/',"scatter.png"))
}

SeuratCombined <- function(seurat,combined,vdjdir){
    ### 与转录组数据联合分析
    #seurat <- readRDS('/PERSONALBIO/work/singlecell/s01/workdir/05/PN20230329018/SPL202304471/summary/Rds/All_sample_combined.rds')
    library(data.table)
    Idents(seurat) = 'seurat_clusters'
    seurat$cluster = paste0('C',seurat$seurat_clusters)
    str(combined[[1]],1)
    colnames(seurat) %>% head()
    seurat <- combineExpression(combined,
                seurat, 
                  cloneCall=ctype, 
                #   group.by = "sample",
                  proportion = FALSE, 
                  cloneTypes=c(Single=1, Small=5, Medium=20, Large=100, Hyperexpanded=500))
    #08.Advanced.Analysis
    outdir=paste0(vdjdir,'/','08.seurat',sep="")
    if(!file.exists(outdir)){
        dir.create(outdir)
    }
    colorblind_vector <- colorRampPalette(rev(c("#0D0887FF", "#47039FFF", 
              "#7301A8FF", "#9C179EFF", "#BD3786FF", "#D8576BFF",
              "#ED7953FF","#FA9E3BFF", "#FDC926FF", "#F0F921FF")))

    slot(seurat, "meta.data")$cloneType <- factor(slot(seurat, "meta.data")$cloneType, 
                levels = c("Hyperexpanded (100 < X <= 500)", 
                           "Large (20 < X <= 100)", 
                            "Medium (5 < X <= 20)", 
                            "Small (1 < X <= 5)", 
                            "Single (0 < X <= 1)", NA))
    DimPlot(seurat, group.by = "cloneType",order=TRUE) +
        scale_color_manual(values = cols)
    ggsave(file=paste0(outdir,'/',"Clonotype.abundance.png"),height = 5,width = 8) 
    ggsave(file=paste0(outdir,'/',"Clonotype.abundance.pdf"),height = 5,width = 8)


    Idents(seurat) = 'cluster'
    unique(seurat$sample)[1]

    mergecmb <- rbindlist(combined, use.names=TRUE)
    for (group in unique(mergecmb$ID)){
        meta <- seurat@meta.data
        unique_seq = sort(table(meta[meta$group==group,]$CTaa),decreasing = T)
        CTaa = names(unique_seq[1:5])
        seurat <- highlightClonotypes(seurat,
              cloneCall= ctype,
              sequence = CTaa)
        DimPlot(seurat, group.by = "highlight",order=TRUE) +
        theme(plot.title = element_blank())+ scale_color_manual(values = cols)
        ggsave(file=paste0(outdir,'/',group,".top5clonotype.pdf"),width=11)
        ggsave(file=paste0(outdir,'/',group,".top5clonotype.png"),width=11)
    }

    Idents(seurat) = 'cluster'
    occupiedscRepertoire(seurat, x.axis = "ident",label = FALSE) +  scale_fill_manual(values=cols)
    ggsave(file=paste0(outdir,'/',"occupiedscRepertoire.pdf"),width=12)
    ggsave(file=paste0(outdir,'/',"occupiedscRepertoire.png"),width=12)  

    #Just assigning the normal colors to each cluster
    #Graphing the chord diagram
    # ggsave(file=paste0(outdir,'/',"circlize.pdf"))
    # ggsave(file=paste0(outdir,'/',"circlize.png")) 
}