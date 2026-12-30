suppressMessages(library("optparse"))
suppressMessages(library("WGCNA"))
suppressMessages(library("reshape2"))
suppressMessages(library("hash"))
suppressMessages(library(stringr))

argv =commandArgs(T)

####################################################################
#option

option_list <- list(
    make_option(c("-o", "--outdir"), default=".", help="outdir"),
    make_option(c("-s", "--sample"), help="group info, eg. group tab sample"),
    make_option(c("-e", "--exp"), help="fpkm"),
    make_option(c("-t", "--trait"), help="optional, trait data"),
    make_option(c("-g", "--topGene"), type="integer", default=5000, help="optional, number of genes for WGCNA, default 5000"),
    make_option(c("-q", "--rsquaredCut"), default=0.85, help="optional, RsquareCut for pickSoftThreshold, default 0.85"),
    make_option(c("-p", "--power"), type="integer", help="optional, 1:30 power value for downAnalysis"),

    make_option("--sampleCluster", action="store_true", default=F, help="only sampleCluster"),
    make_option("--pickSoftThreshold", action="store_true",default=F, help="only pickSoftThreshold"),
    make_option("--moduleNetwork", action="store_true", default=F, help="only moduleNetwork"),
    make_option("--heatmapNetwork", action="store_true", default=F, help="only heatmapNetwork"),
    make_option("--moduleTraitCor", action="store_true", default=F, help="only moduleTraitCor"),
    make_option("--cytoscape", action="store_true", default=F, help="only cytoscape")
)

if(length(argv)==0){
    print("Usage: Rscript WGCNA.r -h|--help ")
    quit()
}

opt <- parse_args(OptionParser(
    usage = "usage: %prog [options]",
    option_list = option_list,
    add_help_option = T,
    description="\nDecription: Script for WGCNA\n"))

####################################################################
#createDir

createDir <- function(dir){
    if(!dir.exists(dir)){
        dir.create(dir)
    }
}
createDir(opt$outdir)

####################################################################
#createTrait: if not specified trait, use group info as trait

createTrait <- function(sample){
    hash <- hash(rownames(sample), sample[,1])
    group = sample[,1][!duplicated(sample[,1])]
    trait = as.data.frame(matrix(0, nrow=length(rownames(sample)), ncol=length(group)))
    rownames(trait)=rownames(sample)
    colnames(trait)=group
    for (s in rownames(sample)) {
        for (g in group) {
            if (hash[[s]]==g){
                trait[s,g]=1
            }
        }
    }
    return(trait)
}

####################################################################
#sampleCluster

sampleCluster <- function(opt, dir){
    sample <- read.table(opt$sample, sep="\t", row.names=2, stringsAsFactors=F, quote="")
    colnames(sample)="Group"
    exp <- read.table(opt$exp, sep="\t", row.names=1, header=T, stringsAsFactors=F, quote="")

    if("trait" %in% names(opt)){
        trait <- read.table(opt$trait, sep="\t", row.names=1, header=T, stringsAsFactors=F, quote="")
    }else{
        trait <- createTrait(sample)
    }

    defaultGene = dim(exp)[1]
    defaultSample = dim(exp)[2]
    print(paste("DefaultGene:", defaultGene, "DefaultSample:", defaultSample, sep=" "))

    defaultName=read.table(opt$exp,nrow=1,head=F)
    defaultName=t(defaultName[1,c(2:dim(defaultName)[2])])
    colnames(exp)=defaultName

    selectGene = opt$topGene
    if(defaultGene<opt$topGene){
        selectGene=defaultGene
    }

    exp=exp[order(apply(exp,1,mad), decreasing = T)[1:selectGene],]
    expTrans = as.data.frame(t(exp[, rownames(sample)]))

    gsg = goodSamplesGenes(expTrans, verbose = 3);
    if (!gsg$allOK){
        if (sum(!gsg$goodGenes)>0) 
           printFlush(paste("Removing genes:", paste(names(expTrans)[!gsg$goodGenes], collapse = ", ")))
        if (sum(!gsg$goodSamples)>0) 
           printFlush(paste("Removing samples:", paste(rownames(expTrans)[!gsg$goodSamples], collapse = ", ")))
        expTrans = expTrans[gsg$goodSamples, gsg$goodGenes]
    }
    goodGene = dim(expTrans)[2]
    goodSample = dim(expTrans)[1]
    print(paste("GoodGene:", goodGene, "GoodSample:", goodSample, sep=" "))

    sampleTree = hclust(dist(expTrans), method = "average");
    h_cut=1+max(sampleTree$height)
    clust = cutreeStatic(sampleTree, cutHeight = h_cut, minSize = 2)
    keepSamples = (clust==1)
    expFinal = expTrans[keepSamples, ]
    finalGenes = ncol(expFinal)
    finalSamples = nrow(expFinal)
    print(paste("FinalGene:", finalGenes, "FinalSample:", finalSamples, sep=" "))

    allTraits=data.frame(sample=rownames(sample),group=sample[,1],trait)
    datTraits=data.frame(Group=as.numeric(as.factor(allTraits$group)),allTraits[3:length(allTraits)])
    colnames(datTraits)=c("Group",colnames(trait))
    rownames(datTraits) = allTraits[match(rownames(expFinal), allTraits$sample),1]
    collectGarbage()

    sampleTree2 = hclust(dist(expFinal), method = "average")
    traitColors = numbers2colors(datTraits, signed = FALSE)

    pdf(file = paste(dir, "1_sample_Clustering_Group.pdf", sep="/"), width = 12, height = 9)
    plotDendroAndColors(sampleTree2, traitColors,
                        groupLabels = names(datTraits),
                        main = "Sample dendrogram and trait heatmap")
    
    dev.off()
    filename = paste(dir, "01-dataInput.RData", sep="/")
    save(expFinal, datTraits, file = filename)
}

####################################################################
#estimateSoftThreshold: default RsquaredCut 0.85. also support custom power value.

estimateSoftThreshold <- function(data, opt, dir){
    lnames = load(file = data)
    options(stringsAsFactors = FALSE)
    powers = c(1:30)
    sft = pickSoftThreshold(expFinal, RsquaredCut = opt$rsquaredCut, powerVector = powers, verbose = 5)

    pdf(paste(dir, "2_pickSoftThreshold_Power.pdf", sep="/"), width = 9, height = 5)
    par(mfrow = c(1,2))
    cex1 = 0.6

    plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
         xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
         main = paste("Scale independence"))
    text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
         labels=powers,cex=cex1,col="red")

    abline(h=opt$rsquaredCut,col="red")

    plot(sft$fitIndices[,1], sft$fitIndices[,5],
         xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
         main = paste("Mean connectivity"))
    text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
    dev.off()

    power = sft$powerEstimate

    if(!("power" %in% names(opt)) && is.na(power)){
        print("there is no value more than RsquaredCut. Please choose a power value by yourself")
        quit()
    }

    filename = paste(dir, "02-power.RData", sep="/")
    save(power, file = filename)
    write.table(power,paste(dir, "powerChoose.txt", sep="/"), col.names=F,row.names=F,quote=F, sep="\t")
}

####################################################################
#conModuleNetwork

conModuleNetwork <- function(exp, power, opt, dir){
    load(file = exp)
    load(file = power)

    if("power" %in% names(opt)){
        power = opt$power
    }
    filename = paste(dir, "03-power.RData", sep="/")
    save(power, file = filename)

    net = blockwiseModules(expFinal, power = power,
                       TOMType = "unsigned", minModuleSize = 30,
                       reassignThreshold = 0, mergeCutHeight = 0.25,
                       numericLabels = TRUE, pamRespectsDendro = FALSE,
                       saveTOMs = TRUE,
                       saveTOMFileBase = paste(dir, "moduleNetworkTOM", sep="/"),
                       verbose = 3)

    pdf(paste(dir, "3_module_network.pdf", sep="/"), width = 12, height = 9)
    mergedColors = labels2colors(net$colors)
    plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                        "Module colors",
                        dendroLabels = FALSE, hang = 0.03,
                        addGuide = TRUE, guideHang = 0.05)
    dev.off()

    moduleLabels = net$colors
    moduleColors = labels2colors(net$colors)
    print(table(moduleColors))
    MEs = net$MEs
    geneTree = net$dendrograms[[1]]
    filename = paste(dir, "03-networkConstruction-auto.RData", sep="/")
    save(MEs, moduleLabels, moduleColors, geneTree, file = filename)
}

####################################################################
#conHeatmapNetwork

conHeatmapNetwork <- function(exp, power, net, opt, dir){
    load(file = exp)
    load(file = power)
    load(file = net)

    if("power" %in% names(opt)){
        power = opt$power
    }
    filename = paste(dir, "04-power.RData", sep="/")
    save(power, file = filename)

    dissTOM = 1-TOMsimilarityFromExpr(expFinal, power = power)
    save(dissTOM, file = paste(dir, "04-dissTOM.RData", sep="/"))

    plotTOM = dissTOM^7
    diag(plotTOM) = NA
    nSelect = length(geneTree[[3]])
    if(nSelect>10000){nSelect=10000}
    set.seed(10)
    select = sample(1:(dim(dissTOM)[1]), size = nSelect)
    selectTOM = dissTOM[select, select]
    selectTree = hclust(as.dist(selectTOM), method = "average")
    selectColors = moduleColors[select]
    plotDiss = selectTOM^7
    diag(plotDiss) = NA

    pdf(paste(dir, "4_heatmap_select.pdf", sep="/"), width = 9, height = 9)
    TOMplot(plotDiss, selectTree, selectColors, main = "Network heatmap plot, selected genes")
    dev.off()
}

####################################################################
#conModuleTraitCor

conModuleTraitCor <- function(exp, net, dir){
    load(file = exp)
    load(file = net)

    MEs = moduleEigengenes(expFinal, moduleColors)$eigengenes
    mergeMEs = merge(data.frame(sample=rownames(MEs), MEs), data.frame(sample=rownames(datTraits), datTraits[2:length(datTraits)]), by="sample")
    rownames(mergeMEs) = rownames(MEs)

    colnames(mergeMEs) = c("sample", colnames(MEs), colnames(datTraits[2:length(datTraits)]))
    MET = orderMEs(mergeMEs[,-1])

    pdf(paste(dir, "5_eigengenes_trait.pdf", sep="/"), width = 5, height = 7.5)
    par(cex = 0.4)
    plotEigengeneNetworks(MET, "", marDendro = c(0,4,1,2), marHeatmap = c(6,6,2,2), cex.lab = 1, xLabelsAngle = 90)
    dev.off()

    write.table(MET,paste(dir, "MET.txt", sep="/"),col.names=T,row.names=F,quote=F,sep="\t")

    pdf(paste(dir, "5_eigengenes_trait_seprate.pdf", sep="/"), width = 6, height = 6)
    sizeGrWindow(6,6);
    par(cex = 0.4)
    plotEigengeneNetworks(MET, "Eigengene dendrogram", marDendro = c(0,4,2,0),
                          plotHeatmaps = FALSE)
    par(cex = 1.0)
    plotEigengeneNetworks(MET, "Eigengene adjacency heatmap", marHeatmap = c(4,4,2,2),
                          plotDendrograms = FALSE, xLabelsAngle = 90)
    dev.off()

    MEs_col = MEs
    MEs_col = orderMEs(MEs_col)
    modTraitCor = cor(MEs_col, datTraits[2:length(datTraits)], use = "p")
    modTraitP = corPvalueStudent(modTraitCor, nrow(expFinal))
    textMatrix = paste(signif(modTraitCor, 2), "\n(", signif(modTraitP, 1), ")", sep = "")
    dim(textMatrix) = dim(modTraitCor)
    
    pdf(paste(dir, "5_selct.pdf", sep="/"), width = 7, height = 6)
    labeledHeatmap(Matrix = modTraitCor, xLabels = colnames(datTraits[2:length(datTraits)]),
                   yLabels = colnames(MEs_col),
                   cex.lab = 0.5,
                   ySymbols = colnames(MEs_col), colorLabels = FALSE,
                   colors = blueWhiteRed(50),
                   textMatrix = textMatrix, setStdMargins = T,
                   cex.text = 0.5, zlim = c(-1,1),
                   main = paste("Module-trait relationships"))
    dev.off()
    save(modTraitCor, file = paste(dir, "05-modTraitCor.RData", sep="/"))

    geneModuleCor = as.data.frame(cor(expFinal, MEs_col, use = "p"))
    MMPvalue = as.data.frame(corPvalueStudent(as.matrix(geneModuleCor), nrow(expFinal)))

    geneTraitCor = as.data.frame(cor(expFinal, datTraits[2:length(datTraits)], use = "p"))
    geneTraitP = as.data.frame(corPvalueStudent(as.matrix(geneTraitCor), nrow(expFinal)))

    maxCor = which(abs(modTraitCor)==max(abs(modTraitCor[-which(rownames(modTraitCor)=="MEgrey"),])), arr.ind=T)
    modNames = substring(colnames(MEs_col), 3)

#    for(i in 1:nrow(maxCor)){
        rowNum = maxCor[1,1]
        colNum = maxCor[1,2]

        selectModule = substring(rownames(modTraitCor), 3)[rowNum]
        selectTrait = colnames(modTraitCor)[colNum]
        print(paste("Max cor value: ", selectModule, selectTrait, sep=","))

        module_column = match(selectModule, modNames)
        trait_column = match(selectTrait,colnames(datTraits[2:length(datTraits)]))
        moduleGenes = moduleColors == selectModule
        
        selectModuleTraitData = data.frame(rownames(geneModuleCor[moduleGenes,]), geneModuleCor[moduleGenes, module_column], geneTraitCor[moduleGenes, trait_column])
        colnames(selectModuleTraitData) = c("Gene", selectModule, selectTrait)
        write.table(selectModuleTraitData, paste(dir, paste("5_select", selectModule, selectTrait, "cor.txt", sep="."), sep="/"),col.names=T,row.names=F,quote=F,sep="\t")

        pdf(paste(dir, paste("5_select", selectModule, selectTrait, "scatter.pdf", sep="."), sep="/"), width = 7, height = 7)
        sizeGrWindow(7, 7)
        par(mfrow = c(1,1))
        verboseScatterplot(abs(geneModuleCor[moduleGenes, module_column]),
                       abs(geneTraitCor[moduleGenes, trait_column]),
                       xlab = paste("Module Membership in", selectModule, "module"),
                       ylab = paste("Gene significance for", selectTrait),
                       main = paste("Module membership vs. gene significance\n"),
                       cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = selectModule)
        dev.off()
#    }
}

####################################################################
#conCytoscape

conCytoscape <- function(exp, net, tom, MET, dir){
    load(file = exp)
    load(file = net)
    load(file = tom)

    MET = read.table(MET, header=F, nrow=1 , sep="\t")[1,]
    moduleMET = as.vector(t(MET[which(grepl("^ME", t(MET)))]))
    probes = names(expFinal)
    TOM=1-dissTOM
    threshold_network = 0.1

    for(module in moduleMET){
        moduleName = sub("ME", "", module)
        geneInModule = is.finite(match(moduleColors, moduleName))
        modProbes = probes[geneInModule]
        modGenes = c()
        modTOM = TOM[geneInModule, geneInModule]
        dimnames(modTOM) = list(modProbes, modProbes)

        write.table(rownames(modTOM),paste(dir, paste(moduleName,".rna.list.txt",sep=""), sep="/"),quote=F,sep="\t",col.names=F,row.names=F)

        edgeFile = ""
        nodeFile = ""
        attrFile = ""

        if(moduleName=="all"){
           edgeFile = paste(dir, "CytoscapeInput-edges-all.threshold_network.txt", sep="/")
           nodeFile = paste(dir, "CytoscapeInput-nodes-all.threshold_network.txt", sep="/")
           attrFile = paste(dir, "CytoscapeInput-edges-all.threshold_network.attributes.txt", sep="/")

            cyt = exportNetworkToCytoscape(TOM,
              edgeFile = edgeFile,
              nodeFile = nodeFile,
              weighted = TRUE,
              threshold = threshold_network,
              nodeNames = probes,
              altNodeNames = probes,
              nodeAttr = moduleColors);
        }else{
            edgeFile = paste(dir, paste("CytoscapeInput-edges-", moduleName, ".",threshold_network,".txt", sep=""), sep="/")
            nodeFile = paste(dir, paste("CytoscapeInput-nodes-", moduleName, ".",threshold_network,".txt", sep=""), sep="/")
            attrFile = paste(dir, paste("CytoscapeInput-edges-", moduleName, ".",threshold_network,".attributes.txt", sep=""), sep="/")

            cyt = exportNetworkToCytoscape(modTOM,
              edgeFile = edgeFile,
              nodeFile = nodeFile,
              weighted = TRUE,
              threshold = threshold_network,
              nodeNames = modProbes,
              altNodeNames = modGenes,
              nodeAttr = moduleColors[geneInModule]);
        }

        edges = read.table(edgeFile, header=T, sep="\t", stringsAsFactors=F, quote="")
        nodes = read.table(nodeFile, header=T, sep="\t", stringsAsFactors=F, quote="")

        edges = edges[,c(1,2)][!duplicated(edges[,c(1,2)]),]
        table1 = as.data.frame(table(edges[,1]))
        table2 = as.data.frame(table(edges[,2]))
        nodes$degree = sapply(nodes[,1], function(x)sum(table1[which(table1==x),2], table2[which(table2==x),2]))
        colnames(nodes) = c("node", "regulation", "type", "degree")

        write.table(nodes, attrFile, quote=F,sep="\t",col.names=T,row.names=F)
    }
}

####################################################################

main <- function(){
    analysisAll=F
    sampleClusterData = paste(opt$outdir, "01sampleCluster/01-dataInput.RData", sep="/")
    powerData = paste(opt$outdir, "02pickSoftThreshold/02-power.RData", sep="/")
    moduleNetworkData = paste(opt$outdir, "03moduleNetwork/03-networkConstruction-auto.RData", sep="/")
    dissTOMData = paste(opt$outdir, "04heatmapNetwork/04-dissTOM.RData", sep="/")
    METData = paste(opt$outdir, "05moduleTraitCor/MET.txt", sep="/")

    if(!opt$sampleCluster && !opt$pickSoftThreshold && !opt$moduleNetwork && !opt$heatmapNetwork && !opt$moduleTraitCor && !opt$cytoscape) {
        analysisAll=T
    }

    if(analysisAll || opt$sampleCluster){
        dir = file.path(opt$outdir, "01sampleCluster")
        createDir(dir)
        sampleCluster(opt, dir)
    }

    if(analysisAll || opt$pickSoftThreshold){
        dir = file.path(opt$outdir, "02pickSoftThreshold")
        createDir(dir)
        estimateSoftThreshold(sampleClusterData, opt, dir)
    }

    if(analysisAll || opt$moduleNetwork){
        dir = file.path(opt$outdir, "03moduleNetwork")
        createDir(dir)
        conModuleNetwork(sampleClusterData, powerData, opt, dir)
    }

    if(analysisAll || opt$heatmapNetwork){
        dir = file.path(opt$outdir, "04heatmapNetwork")
        createDir(dir)
        conHeatmapNetwork(sampleClusterData, powerData, moduleNetworkData, opt, dir)
    }

    if(analysisAll || opt$moduleTraitCor){
        dir = file.path(opt$outdir, "05moduleTraitCor")
        createDir(dir)
        conModuleTraitCor(sampleClusterData, moduleNetworkData, dir)
    }

    if(analysisAll || opt$cytoscape){
        dir = file.path(opt$outdir, "06moduleCytoscapeNetwork")
        createDir(dir)
        conCytoscape(sampleClusterData, moduleNetworkData, dissTOMData, METData, dir)
    }
}
main()