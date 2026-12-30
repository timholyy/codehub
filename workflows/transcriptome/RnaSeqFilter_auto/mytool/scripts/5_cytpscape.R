argv  = commandArgs(TRUE)
threshold_network = as.numeric(argv[1]) # larger threshold_network, smaller network
FPKM=argv[2] # if U need nit the file, give characters "none"
modules=argv[3]

#modules =names(MET)[c(6:7)] # select module
library(WGCNA)

# Load the expression and trait data saved in the first part
lnames = load(file = "01-dataInput.RData");
#The variable lnames contains the names of loaded variables.
lnames
# Load network data saved in the second part.
lnames = load(file = "02-networkConstruction-auto.RData");

lnames = load(file = "03-dissTOM.RData")




#=====================================================================================
#
#  Code chunk 4
# 这里我们提供与关注特征（Group）相关的两个模块的基因 names(MET)[c(6:7)]
# [1] "MEdarkolivegreen" "MEgreenyellow"

# Cytoscape 
#=====================================================================================
# threshold_network=0.2 # larger threshold_network, smaller network
#modules =names(MET)[c(6:7)] # select module
#modules=c("darkolivegreen","greenyellow")
#modules="darkolivegreen"
#modules="greenyellow"
# Recalculate topological overlap if needed
#TOM = TOMsimilarityFromExpr(datExpr, power = power_choose);
TOM=1-dissTOM
# Read in the annotation file
annot = read.table(file = FPKM,head=T);
# Select modules

# Select module probes
probes = names(datExpr)
inModule = is.finite(match(moduleColors, modules));
modProbes = probes[inModule];
modGenes = annot$gene_id[match(modProbes, annot$transcript_id)];

if(FPKM == "none"){
	modGenes=modProbes
}

#probes = names(datExpr)
#inModule = is.finite(match(moduleColors, modules));
#modProbes = probes[inModule];
#modGenes=modProbes


#modGenes = annot$gene_symbol[match(modProbes, annot$substanceBXH)];
# Select the corresponding Topological Overlap
modTOM = TOM[inModule, inModule];
dimnames(modTOM) = list(modProbes, modProbes)


# Export the network into edge and node list files Cytoscape can read
if(modules=="all"){
	cyt = exportNetworkToCytoscape(TOM,
	  edgeFile = paste("CytoscapeInput-edges-all.threshold_network.txt", sep=""),
	  nodeFile = paste("CytoscapeInput-nodes-all.threshold_network.txt", sep=""),
	  weighted = TRUE,
	  threshold = threshold_network,
	  nodeNames = names(datExpr),
	  altNodeNames = annot$gene_id,
	  nodeAttr = moduleColors);
}else{
	cyt = exportNetworkToCytoscape(modTOM,
	  edgeFile = paste("CytoscapeInput-edges-", paste(modules, collapse="-"), ".",threshold_network,".txt", sep=""),
	  nodeFile = paste("CytoscapeInput-nodes-", paste(modules, collapse="-"), ".",threshold_network,".txt", sep=""),
	  weighted = TRUE,
	  threshold = threshold_network,
	  nodeNames = modProbes,
	  altNodeNames = modGenes,
	  nodeAttr = moduleColors[inModule]);
}
	
write.table(rownames(modTOM),paste(modules,".rna.list.txt",sep=""),quote=F,sep="\t",col.names=F,row.names=F)


