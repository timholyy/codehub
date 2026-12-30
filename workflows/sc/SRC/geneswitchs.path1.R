library(optparse)
option_list <- list(
  make_option(c('-r','--rds'),help="monocle rds path"),
  make_option(c('-s','--species'),help="species of analysis",default = "hsa"),
  make_option(c('-t','--state'),help="state of monocle select,split by ,"),
  make_option(c('-o','--outdir'),help="outdir",default = "./")
)
opt <- parse_args( OptionParser(option_list=option_list))
library(GeneSwitches)
library(ggplot2)
library(Seurat)
library(SingleCellExperiment)
outdir <- opt$outdir
species <- opt$species
rds <- opt$rds
state <- opt$state
if (!(file.exists(outdir))){
    dir.create(outdir)
}
if(species == "mmu"){
    load("/PERSONALBIO/work/singlecell/s02/software/script/geneswitchs/pathway/mmu/pathways.RData")
    msigdb_h_c2_c5 <- msigdb_mmu_h_c2_c5
}
#rds <- "/PERSONALBIO/work/singlecell/s02/proj_doing/M02/S202212006/21.monocle/dpFeature_output//monocle.rds"
states <-unlist(strsplit(state,split=","))
cardiac_monocle2 <- readRDS(rds)
logexpdata <- LogNormalize(cardiac_monocle2@assayData$exprs)
p1 <- plot_monocle_State(cardiac_monocle2)
ggsave(p1,file=paste0(outdir,"/monocle.state.png"),width=6,height=3)
ggsave(p1,file=paste0(outdir,"/monocle.state.pdf"),width=6,height=3)
sce_p1 <- convert_monocle2(monocle2_obj = cardiac_monocle2, 
                           states = states, expdata = logexpdata)
print(head(sce_p1))
library(parallelly)
sce_p1 <- binarize_exp(sce_p1, ncores = 1,fix_cutoff = TRUE, binarize_cutoff = 0.2)
sce_p1 <- find_switch_logistic_fastglm(sce_p1, downsample = TRUE, show_warning = FALSE)
## filter top 15 best fitting switching genes among all the genes
sg_allgenes <- filter_switchgenes(sce_p1, allgenes = TRUE, topnum = 30)
## filter top 15 best fitting switching genes among surface proteins and TFs only
sg_gtypes <- filter_switchgenes(sce_p1, allgenes = FALSE, topnum = 20,
                                genelists = gs_genelists, genetype = c("Surface proteins", "TFs"))
## combine switching genes and remove duplicated genes from sg_allgenes
sg_vis <- rbind(sg_gtypes, sg_allgenes[setdiff(rownames(sg_allgenes), rownames(sg_gtypes)),])

p2 <- plot_timeline_ggplot(sg_vis, timedata = sce_p1$Pseudotime, txtsize = 3)
ggsave(p2,file=paste0(outdir,"/swith.gene.png"),width=6,height=3)
ggsave(p2,file=paste0(outdir,"/swith.gene.pdf"),width=6,height=3)

genedir <- paste(outdir,"gene.exp.top30",sep="/")
if (!(file.exists(genedir))){
    dir.create(genedir)
}

for(gene in rownames(sg_vis)){
    p <- plot_gene_exp(sce_p1, gene = gene, reduction = "monocleRD", downsample = F)
    ggsave(p,file=paste0(genedir,"/",gene,".exp.png"))
    ggsave(p,file=paste0(genedir,"/",gene,".exp.pdf"))
}

## filter genes for pathway analysis using r^2 cutoff 0.1
sg_pw <- filter_switchgenes(sce_p1, allgenes = TRUE, r2cutoff = 0.1)
## apply hypergeometric test and determine the switching time
switch_pw <- find_switch_pathway(rowData(sce_p1), sig_FDR = 0.05,
                                 pathways = msigdb_h_c2_c5, sg_pw)
## remove redundant pathways
switch_pw_reduce <- reduce_pathways(switch_pw, pathways = msigdb_h_c2_c5, 
                                    redundant_pw_rate = 0.8)

p3 <- plot_pathway_density(switch_pw_reduce[1:10,], sg_pw, orderbytime = TRUE)
ggsave(p3,file=paste0(outdir,"/pathway.top10.png"),width=15)
ggsave(p3,file=paste0(outdir,"/pathway.top10.pdf"),width=15)
#> Picking joint bandwidth of 2.49

sg_vis <- filter_switchgenes(sce_p1, topnum = 50, pathway_name = rownames(switch_pw_reduce[1:2,]))
p4 <- plot_timeline_ggplot(sg_vis, timedata=sce_p1$Pseudotime, txtsize=3)
ggsave(p4,file=paste0(outdir,"/pathwaytop2.gene.png"))
ggsave(p4,file=paste0(outdir,"/pathwaytop2.gene.pdf"))

