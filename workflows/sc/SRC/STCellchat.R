suppressMessages({
library(CellChat)
library(patchwork)
options(stringsAsFactors = FALSE)
library(Seurat)
library(future)
library(ComplexHeatmap)
library(optparse)
})

print('debug:zhong.chen@personalbio.cn')
option_list <- list(
  make_option(c('-r','--rds'),help="the path of rds",default = "./D2.seurat.rds"),
  make_option(c('-j','--json_path'),help="json文件的上一级目录",default = "./"),
  make_option(c('-s','--species'),help="species human or mouse",default = "human"),
  make_option(c('-i','--ident'),help="celltype or seurat_clusters",default = "seurat_clusters"),
  make_option(c('-o','--outdir'),help="outdir",default = "./result")
)
opt <- parse_args( OptionParser(option_list=option_list) )

rdspath = opt$rds
json_path = opt$json_path
species = opt$species
ident = opt$ident
outdir = opt$outdir

dir.create(outdir)

#1.读取所需数据
VisumST <- readRDS(rdspath)
#改细胞类型名称
if (ident == "seurat_clusters") {
  VisumST$celltype <- paste0("cluster_",VisumST$seurat_clusters)
  } else if (ident == "celltype") {
  unique(VisumST$celltype)
  }
#VisumST <- subset(VisumST,downsample = 100)
Idents(VisumST) <- "celltype"
p <- SpatialDimPlot(VisumST, label = T, label.size = 1)
ggsave(paste0(outdir,"/VisumST.png"),p,height = 7,width = 7)
ggsave(paste0(outdir,"/VisumST.pdf"),p,height = 7,width = 7)

#2.预处理cellchat所需数据
data.input = GetAssayData(VisumST, slot = "data", assay = "Spatial")
meta = data.frame(labels = Idents(VisumST), row.names = names(Idents(VisumST)))
unique(meta$labels)
spatial.locs = GetTissueCoordinates(VisumST, scale = NULL, cols = c("imagerow", "imagecol"))
scale.factors = jsonlite::fromJSON(txt = file.path(json_path,'scalefactors_json.json'))
scale.factors = list(spot.diameter = 65, spot = scale.factors$spot_diameter_fullres, # these two information are required
                     fiducial = scale.factors$fiducial_diameter_fullres, hires = scale.factors$tissue_hires_scalef, lowres = scale.factors$tissue_lowres_scalef # these three information are not required
)
##runcellchat
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels",
                           datatype = "spatial", coordinates = spatial.locs, scale.factors = scale.factors)

if (species == "human") {
  CellChatDB <- CellChatDB.human
  } else if (species == "mouse") {
  CellChatDB <- CellChatDB.mouse
  } else {
  print("no species")
  q()
}

CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat@DB <- CellChatDB.use
cellchat <- subsetData(cellchat)
future::plan("multisession", workers = 20)
future::plan("multicore", workers = 10)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
if (species == "human") {
  cellchat <- projectData(cellchat, PPI.human)
} else if (species == "mouse") {
  cellchat <- projectData(cellchat, PPI.mouse)
} else {
  print("no species")
  q()
}



cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat, type = "truncatedMean", trim = 0.1,distance.use = TRUE, interaction.length = 200, scale.distance = 0.01)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

saveRDS(cellchat,"cellchat_subset.rds")

  groupSize <- as.numeric(table(cellchat@idents))
  pdf(paste0(outdir,"/","ggregated-cell-cell-communication-network_Number.of.interactions.pdf"),height = 9,width = 7)
  netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
  dev.off()
  png(paste0(outdir,"/","ggregated-cell-cell-communication-network.png_Number.of.interactions.png"),height =1080,width = 720)
  netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
  dev.off()
  pdf(paste0(outdir,"/","ggregated-cell-cell-communication-network_Interaction.weights-strength.pdf"),height = 9,width = 7)
  netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
  dev.off()
  png(paste0(outdir,"/","ggregated-cell-cell-communication-network_Interaction.weights-strength.png"),height =1080,width = 720)
  netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
  dev.off()


mat <- cellchat@net$weight
circos_out=paste0(outdir,"/","circos_plot/")
if (!dir.exists(circos_out)){
    dir.create(circos_out)
}
  for (i in 1:nrow(mat)) {
    mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
    mat2[i, ] <- mat[i, ]
    pdf(paste0(circos_out,"/",rownames(mat)[i],".cell-cell-communication-network.pdf"))
    netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
    dev.off()
    
    png(paste0(circos_out,"/",rownames(mat)[i],".cell-cell-communication-network.png"))
    netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
    dev.off()
  }
  

pathways.show.all <- cellchat@netP$pathways
  # check the order of cell identity to set suitable vertex.receiver
  # levels(cellchat@idents)
  number_choose=floor(length(unique(cellchat@idents))/2)
  vertex.receiver = seq(1,number_choose)
  netAnalysis_contribution_out=paste0(outdir,"/","netAnalysis_contribution_out/")
  if (!dir.exists(netAnalysis_contribution_out)){
    dir.create(netAnalysis_contribution_out)
  }
  
  hierarchy_out=paste0(outdir,"/","hierarchy_plot/")
  if (!dir.exists(hierarchy_out)){
    dir.create(hierarchy_out)
  }
  
  Chord_out=paste0(outdir,"/","Chord_plot/")
  if (!dir.exists(Chord_out)){
    dir.create(Chord_out)
  }
  
  Circle_out=paste0(outdir,"/","Circle_plot/")
  if (!dir.exists(Circle_out)){
    dir.create(Circle_out)
  }


for (i in 1:length(pathways.show.all)) {
  # Visualize communication network associated with both signaling pathway and individual L-R pairs
  #netVisual(cellchat, signaling = pathways.show.all[i], vertex.receiver = vertex.receiver, layout = "hierarchy")
  # Compute and visualize the contribution of each ligand-receptor pair to the overall signaling pathway
  gg <- netAnalysis_contribution(cellchat, signaling = pathways.show.all[i])
  ggsave(filename=paste0(netAnalysis_contribution_out,"/",pathways.show.all[i], "_L-R_contribution.pdf"), plot=gg, width = 8, height = 7, units = 'in', dpi = 300)
  ggsave(filename=paste0(netAnalysis_contribution_out,"/",pathways.show.all[i], "_L-R_contribution.png"), plot=gg, width = 8, height = 7, units = 'in', dpi = 300)
  
  #netVisual_aggregate plot
  pdf(paste0(hierarchy_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate.pdf"),width=18,height=12)
  netVisual_aggregate(cellchat, signaling = pathways.show.all[i],layout = "hierarchy" ,vertex.receiver = vertex.receiver)
  dev.off()
  
    
  png(paste0(hierarchy_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate.png"))
  netVisual_aggregate(cellchat, signaling = pathways.show.all[i],layout = "hierarchy" ,vertex.receiver = vertex.receiver)
  dev.off()
  
  
  #netVisual_aggregate circle plot
  pdf(paste0(Circle_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate.circle.pdf"))
  netVisual_aggregate(cellchat, signaling = pathways.show.all[i],layout = "circle")
  dev.off()
  
  png(paste0(Circle_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate.circle.png"))
  netVisual_aggregate(cellchat, signaling = pathways.show.all[i],layout = "circle")
  dev.off()
  
  #Chord diagram
  pdf(paste0(Chord_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate.Chord.pdf"))
  netVisual_aggregate(cellchat, signaling = pathways.show.all[i],layout = "chord")
  dev.off()
  
  png(paste0(Chord_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate.Chord.png"))
  netVisual_aggregate(cellchat, signaling = pathways.show.all[i],layout = "chord")
  dev.off()
}

ST_out=paste0(outdir,"/","ST_plot/")
if (!dir.exists(ST_out)){
  dir.create(ST_out)
}
for (i in 1:length(pathways.show.all)) {
  temp <- tryCatch(
                     {netVisual_aggregate(cellchat, signaling = pathways.show.all[i], layout = "spatial", edge.width.max = 1, vertex.size.max = 0.5, alpha.image = 0.5,vertex.label.cex = 3.5)},
                     warning = function(w) { message('Waring @ ',x) ; return(NA) },
                     error = function(e) { message('Error @ ',x) ; return(NA) },
                     finally = { message('next...') })
                     print(temp)
  ggsave(paste0(ST_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate_ST.pdf"),height = 8,width = 7)
  ggsave(paste0(ST_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate_ST.png"),height = 8,width = 7)
}




heatmap_out=paste0(outdir,"/","heatmap_plot/")
if (!dir.exists(heatmap_out)){
  dir.create(heatmap_out)
}
  
for (i in 1:length(pathways.show.all)) {

pdf(paste0(heatmap_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate.heatmap.pdf"),width = 8, height = 7)
# par(mfrow=c(1,1))
gg <- netVisual_heatmap(cellchat, signaling = pathways.show.all[i], color.heatmap = "Reds")
gg
dev.off()

png(paste0(heatmap_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate.heatmap.png"))
# par(mfrow=c(1,1))
gg <- netVisual_heatmap(cellchat, signaling = pathways.show.all[i], color.heatmap = "Reds")
gg
dev.off()
}
  
#plot alldotplot dir 
pdf(paste0(outdir,"/","signif icant-interactions.all.heatmap.pdf"),width = 24, height = 14)
netVisual_bubble(cellchat, remove.isolate = FALSE)
dev.off()

png(paste0(outdir,"/","signif icant-interactions.all.heatmap.png"))
netVisual_bubble(cellchat, remove.isolate = FALSE)
dev.off()

exp_out=paste0(outdir,"/","expression_plot/")
if (!dir.exists(exp_out)){
  dir.create(exp_out)
}

for (id in cellchat@netP$pathways){
  # pdf(paste0(exp_out,"/","Pathway.",id,".GeneExpression.pdf"),width =8, height = 12)
  gg <- plotGeneExpression(cellchat, signaling =id)
  ggsave(filename=paste0(exp_out,"/","Pathway.",id,".GeneExpression.pdf"), plot=gg, width = 8, height = 7, units = 'in', dpi = 300)
  ggsave(filename=paste0(exp_out,"/","Pathway.",id,".GeneExpression.png"), plot=gg, width = 8, height = 7, units = 'in', dpi = 300)
  
}

#Part IV: Systems analysis of cell-cell communication network
# Compute the network centrality scores


cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
# the slot 'netP' means the inferred intercellular communication network of signaling pathways
mcs_out=paste0(cell_inter_dir,"/","major_contributing_signalingt/")
if (!dir.exists(mcs_out)){
  dir.create(mcs_out)
}

for (id in cellchat@netP$pathways){
  pdf(paste0(mcs_out,"/","Pathway.",id,".netAnalysis_signalingRole_network.pdf"),width =8, height = 12)
  netAnalysis_signalingRole_network(cellchat, signaling = id, width = 10, height = 5, font.size = 10)
  dev.off()
  
  png(paste0(mcs_out,"/","Pathway.",id,".netAnalysis_signalingRole_network.png"))
  netAnalysis_signalingRole_network(cellchat, signaling = id, width = 10, height = 5, font.size = 10)
  dev.off()
  
}

  print("basic plot done ")
  # cell_chat_files=list.files(pattern="png$|svg$")
  # dir.create("07_cellchat_analysis/hierarchy")
  # file.copy(from=cell_chat_files,to="07_cellchat_analysis/hierarchy/")
  # file.remove(cell_chat_files)
  #Visualize the dominant senders (sources) and receivers (targets) in a 2D space
  # Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
  gg1 <- netAnalysis_signalingRole_scatter(cellchat)
  #> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
  # Signaling role analysis on the cell-cell communication networks of interest
  ggsave(filename=paste0(outdir,"/","dominant_senders_receivers.pdf"), plot=gg1, width = 14, height = 7, units = 'in', dpi = 300)
  ggsave(filename=paste0(outdir,"/","dominant_senders_receivers.png"), plot=gg1, width = 14, height = 7, units = 'in', dpi = 300)
  print("netAnalysis_signalingRole_scatter done")
  
  #Identify signals contributing most to outgoing or incoming signaling of certain cell groups
 
   # Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
  pdf(paste0(outdir,"/","signals_incoming_outcoming_groups.pdf"), width = 20, height = 14)
  ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
  ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
  draw(ht1 + ht2)
  dev.off()
  
  png(paste0(outdir,"/","signals_incoming_outcoming_groups.png"))
  ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
  ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
  draw(ht1 + ht2)
  dev.off()
  #Identify global communication patterns to explore how multiple cell types and signaling pathways coordinate together
  print("Cell Chat NMF")
  suppressWarnings(library(NMF))
  suppressWarnings(library(ggalluvial))
  #此处看图需要定义 nPatterns
  pdf(paste0(outdir,"/","Outgoing.NMF.pattern_select.pdf"),width =8, height = 12)
  selectK(cellchat, pattern = "outgoing")
  dev.off()
  png(paste0(outdir,"/","Outgoing.NMF.pattern_select.png"))
  selectK(cellchat, pattern = "outgoing")
  dev.off()
  
  nPatterns = 3
  pdf(paste0(outdir,"/","Outgoing.pattern_cluster.pdf"),width =8, height = 12)
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)
  dev.off()
  png(paste0(outdir,"/","Outgoing.pattern_cluster.png"))
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns,width = 6,height =10)
  dev.off()
  # river plot
  pdf(paste0(outdir,"/","Outgoing.netAnalysis_river.pdf"),width =8, height = 12)
  netAnalysis_river(cellchat, pattern = "outgoing")
  dev.off()
  png(paste0(outdir,"/","Outgoing.netAnalysis_river.png"))
  netAnalysis_river(cellchat, pattern = "outgoing")
  dev.off()
  #dot plot
  pdf(paste0(outdir,"/","Outgoing.netAnalysis_dot.pdf"),width =8, height = 12)
  netAnalysis_dot(cellchat, pattern = "outgoing")
  dev.off()
  png(paste0(outdir,"/","Outgoing.netAnalysis_dot.png"))
  netAnalysis_dot(cellchat, pattern = "outgoing")
  dev.off()
  #此处看图需要定义 nPatterns
  pdf(paste0(outdir,"/","Incoming.NMF.pattern_select.pdf"),width =8, height = 12)
  selectK(cellchat, pattern = "incoming")
  dev.off()
  png(paste0(outdir,"/","Incoming.NMF.pattern_select.png"))
  selectK(cellchat, pattern = "incoming")
  dev.off()
  nPatterns = 3
  pdf(paste0(outdir,"/","Incoming.pattern_cluster.pdf"),width =8, height = 12)
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns)
  dev.off()
  png(paste0(outdir,"/","Incoming.pattern_cluster.png"))
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns,width = 6,height =10)
  dev.off()
  # river plot
  pdf(paste0(outdir,"/","Incoming.netAnalysis_river.pdf"),width =8, height = 12)
  netAnalysis_river(cellchat, pattern = "incoming")
  dev.off()
  png(paste0(outdir,"/","Incoming.netAnalysis_river.png"))
  netAnalysis_river(cellchat, pattern = "incoming")
  dev.off()
  
  #dot plot
  pdf(paste0(outdir,"/","Incoming.netAnalysis_dot.pdf"),width =8, height = 12)
  netAnalysis_dot(cellchat, pattern = "incoming")
  dev.off()
  png(paste0(outdir,"/","Incoming.netAnalysis_dot.png"))
  netAnalysis_dot(cellchat, pattern = "incoming")
  dev.off()







#cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
#for (i in 1:length(pathways.show.all)) {
#  temp <- tryCatch(
#                     {netVisual_aggregate(cellchat, signaling = pathways.show.all[i], layout = "spatial", edge.width.max = 1, vertex.size.max = 0.5, alpha.image = 0.5,vertex.label.cex = 3.5)},
#                     warning = function(w) { message('Waring @ ',x) ; return(NA) },
#                     error = function(e) { message('Error @ ',x) ; return(NA) },
#                     finally = { message('next...') }
#                     )
#  print(temp)
#  ggsave(paste0(hierarchy_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate_ST.pdf"),height = 8,width = 7)
#  ggsave(paste0(hierarchy_out,"/",pathways.show.all[i], "_L-R_netVisual_aggregate_ST.png"),height = 8,width = 7)
#}
#par(mfrow=c(1,1))
#netVisual_aggregate(cellchat, signaling = pathways.show.all[1], layout = "spatial", edge.width.max = 2, alpha.image = 0.2, vertex.weight = "outcoming", vertex.size.max = 3, vertex.label.cex = vertex.receiver)
saveRDS(cellchat, file = paste0(outdir,"cellchat_final.rds"))

