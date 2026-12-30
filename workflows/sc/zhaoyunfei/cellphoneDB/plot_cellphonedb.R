library(argparse)
parser = ArgumentParser(description="Plot CellPhoneDB")
parser$add_argument("--means-path",     "-m", help="Analysis output means. Required.", required=T)
parser$add_argument("--pvalues-path",   "-p", help="Analysis output pvalues. Required.", required=T)
parser$add_argument("--clusters-path",  "-c", help="Barcode clusters file. Required.", required=T)
parser$add_argument("--outdir",         "-o", help="Output directory. Required.", required=T)
parser$add_argument("--sample",         "-s", help="sample name or project name. Required.", required=T)
parser$add_argument("--threshold-pval", "-t", help="pvalue threshold, 0.05", default=0.05, type="double")
args = parser$parse_args()

means.file = args$means_path
pvalues.file = args$pvalues_path
clusters.file = args$clusters_path
outdir = args$outdir
samplename = args$sample
pval.th = args$threshold_pval

dir.create(outdir, showWarnings=F)

library(ggplot2)
library(foreach)
library(pheatmap)
library(reshape2)
library(dplyr)

pvalues = read.table(pvalues.file,head=T,sep="\t",stringsAsFactors=F,check.names=F)
scores = read.table(means.file,head=T,sep="\t",stringsAsFactors=F,check.names=F)



barcode.clusters = read.table(clusters.file,sep="\t",head=T)
clusters = levels(factor(barcode.clusters[,2]))
n = length(clusters)
cluster_pairs = paste(rep(clusters,each=n),"|",rep(clusters,n),sep="")
cluster_pairs1 = paste(rep(clusters,n),"|",rep(clusters,each=n),sep="")

mat = scores[, cluster_pairs]
#rownames(mat) = scores$interacting_pair
pvs = pvalues[,cluster_pairs]
#rownames(pvs) = pvalues$interacting_pair
min.pv = min(pvs[pvs!=0])
#pvs[pvs==0] = 1e-5

indices = which(rowSums(pvs<pval.th)>0)

ann_row = data.frame(scores[indices,c("secreted","receptor_a","receptor_b","is_integrin")])
ann_plot = sapply(1:ncol(ann_row), function(x) "True" %in% ann_row[,x])
if(sum(ann_plot)==0){
	ann_row = NULL
}

ann_cols = list(secreted=c("True"="chocolate3", "False"="#CCCCCC"), receptor_a =c("True"="firebrick1", "False"="#CCCCCC"), receptor_b =c("True"="darksalmon", "False"="#CCCCCC"), is_integrin =c("True"="olivedrab2", "False"="#CCCCCC") )

pdf(file.path(outdir,paste(samplename,".receptor_ligand.scores.heatmap.pdf",sep="")),width=max(n*2-4,4),height=12)
f = pheatmap(mat[indices,], scale="row", treeheight_row=100, cluster_cols=T, show_rownames=F) 
#f = pheatmap(mat[indices,], scale="row", treeheight_row=100, cluster_cols=T, show_rownames=F, annotation_row = ann_row, annotation_colors= ann_cols) 
dev.off()

png(file.path(outdir,paste(samplename,".receptor_ligand.scores.heatmap.png",sep="")),width=max((n*2-4),4)*100,height=12*100,res=100,type="cairo-png")
f = pheatmap(mat[indices,], scale="row", treeheight_row=100, cluster_cols=T, show_rownames=F) 
#f = pheatmap(mat[indices,], scale="row", treeheight_row=100, cluster_cols=T, show_rownames=F, annotation_row = ann_row, annotation_colors= ann_cols) 
dev.off()

pdf(file.path(outdir,paste(samplename,".receptor_ligand.scores.receptor_heatmap.pdf",sep="")),width=max(n*2-4,4),height=12)
pheatmap(mat[indices,],scale="row",  treeheight_row=100, cluster_cols=F, show_rownames=F)
#pheatmap(mat[indices,],scale="row",  treeheight_row=100, cluster_cols=F, show_rownames=F, annotation_row = ann_row, annotation_colors= ann_cols)
dev.off()

png(file.path(outdir,paste(samplename,".receptor_ligand.scores.receptor_heatmap.png",sep="")),width=max((n*2-4),4)*100,height=12*100,res=100,type="cairo-png")
pheatmap(mat[indices,],scale="row",  treeheight_row=100, cluster_cols=F, show_rownames=F)
#pheatmap(mat[indices,],scale="row",  treeheight_row=100, cluster_cols=F, show_rownames=F, annotation_row = ann_row, annotation_colors= ann_cols)
dev.off()

pdf(file.path(outdir,paste(samplename,".receptor_ligand.scores.ligand_heatmap.pdf",sep="")),width=max(n*2-4,4),height=12)
pheatmap(mat[indices, cluster_pairs1], treeheight_row=100, scale="row",  cluster_cols=F, show_rownames=F)
#pheatmap(mat[indices, cluster_pairs1], treeheight_row=100, scale="row",  cluster_cols=F, show_rownames=F, annotation_row = ann_row, annotation_colors= ann_cols)
dev.off()

png(file.path(outdir,paste(samplename,".receptor_ligand.scores.ligand_heatmap.png",sep="")),width=max((n*2-4),4)*100,height=12*100,res=100,type="cairo-png")
pheatmap(mat[indices, cluster_pairs1], treeheight_row=100, scale="row",  cluster_cols=F, show_rownames=F)
#pheatmap(mat[indices, cluster_pairs1], treeheight_row=100, scale="row",  cluster_cols=F, show_rownames=F, annotation_row = ann_row, annotation_colors= ann_cols)
dev.off()


## summary heatmap
sig_count = matrix(rep(0,n*n),ncol=n)

for(i in 1:n){
	for(j in 1:n){
		rl = paste(clusters[i],clusters[j],sep="|")
		lr = paste(clusters[j],clusters[i],sep="|")
		sig_count[i,j]  = sum(pvs[,rl] < pval.th) + sum(pvs[,lr] < pval.th)
	}
}
colnames(sig_count) = clusters
rownames(sig_count) = clusters


col1 = "dodgerblue4"
col2 = 'peachpuff'
col3 = 'deeppink4'
col.heatmap <- colorRampPalette(c(col1,col2,col3 ))( 1000 )

pdf(file.path(outdir,paste(samplename,".cluster_count.heatmap.pdf",sep="")))
pheatmap(sig_count, cluster_cols=F, cluster_rows =F,color=  col.heatmap)
dev.off()

png(file.path(outdir,paste(samplename,".cluster_count.heatmap.png",sep="")),type="cairo-png",width=7*200,height=7*200,res=200)
pheatmap(sig_count, cluster_cols=F, cluster_rows =F,color=  col.heatmap)
dev.off()


## dotplot

pvs_count = rowSums(pvs<pval.th)
score_sum = rowSums(mat)
pair_sum = data.frame(indice = 1:nrow(pvs), pair = pvalues$interacting_pair, pv_count = rowSums(pvs<pval.th), 
	score_sum = rowSums(mat), secreted=pvalues$secreted, receptor_a=pvalues$receptor_a, 
	receptor_b=pvalues$receptor_b, is_integrin=pvalues$is_integrin, id_cp_interaction=pvalues$id_cp_interaction,
	partner_a=pvalues$partner_a, partner_b=pvalues$partner_b, gene_a=pvalues$gene_a, gene_b=pvalues$gene_b)

pair_sum$pv_class = pair_sum$pv_count > 2*n
pair_sum = pair_sum[order(pair_sum$score_sum,decreasing=T),]
pair_sum = pair_sum[order(pair_sum$pv_class,decreasing=T),]
pair_rank = data.frame(pair=pair_sum$pair, id_cp_interaction=pair_sum$id_cp_interaction, 
	partner_a=pair_sum$partner_a, partner_b=pair_sum$partner_b, gene_a=pair_sum$gene_a, gene_b=pair_sum$gene_b,
	secreted=pair_sum$secreted, receptor_a=pair_sum$receptor_a,
	receptor_b=pair_sum$receptor_b, is_integrin=pair_sum$is_integrin, pv_count=pair_sum$pv_count, 
	score_sum=pair_sum$score_sum, rank=1:nrow(pair_sum))

top20.indices = pair_sum$indice[1:20]

#pvalue.melt = melt(pvs[top20.indices,],value.name="pvalue", variable.name="clusters")
#score.melt = melt(mat[top20.indices,],value.name="score",variable.name="clusters")
#pvalue.melt$pair = rep(pvalues$interacting_pair[top20.indices],ncol(pvs))
#score.melt$pair = rep(scores$interacting_pair[top20.indices],ncol(mat))

pvalue.melt = melt(data.frame(pair=pvalues[,2],pvs,check.names=F),value.name="pvalue", variable.name="clusters")
score.melt = melt(data.frame(pair=scores[,2],mat,check.names=F),value.name="score",variable.name="clusters")

plot.data = merge(pvalue.melt, score.melt)
#plot.data$score = log2(plot.data$score+1)
plot.data$sig = -log10(pmax(plot.data$pvalue,1e-5))
plot.data$cluster_a = sapply(as.character(plot.data$clusters), function(x) strsplit(x,"\\|")[[1]][1])
plot.data$cluster_b = sapply(as.character(plot.data$clusters), function(x) strsplit(x,"\\|")[[1]][2])
plot.data = merge(plot.data, pair_rank)
write.table(plot.data, file=file.path(outdir,"plot.data.txt"), quote=F, sep="\t", row.names=F)



my_palette <- colorRampPalette(c("black", "blue", "yellow", "red"), alpha=TRUE)(n=399)

p = plot.data %>% filter(rank<=30 & sig>0) %>%
  ggplot(aes(x=cluster_b,y=pair)) + 
  geom_point(aes(size=sig,color=score)) +
  scale_color_gradientn('Mean expression', colors=my_palette) +
  scale_size(name="-Log10 Pvalue") + 
  theme_bw() + facet_grid(.~cluster_a,scale="free_x") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.text=element_text(size=14, colour = "black"),
        axis.text.x = element_text(angle = 90, hjust = 1),
        axis.text.y = element_text(size=12, colour = "black"),
        axis.title=element_blank(),
        panel.border = element_rect(size = 0.7, linetype = "solid", colour = "black"))

ggsave(filename=file.path(outdir,paste(samplename,".receptor_ligand.significant.dotplot.pdf",sep="")), p, width=ncol(pvs)/5+4, height=8)
ggsave(filename=file.path(outdir,paste(samplename,".receptor_ligand.significant.dotplot.png",sep="")), p, width=ncol(pvs)/5+4, height=8, type="cairo-png")

p2 = plot.data %>% filter(pv_count<10 & score_sum>20 & sig>0.5) %>%
  ggplot(aes(x=cluster_b,y=pair)) +
  geom_point(aes(size=sig,color=score)) +
  scale_color_gradientn('Mean expression', colors=my_palette) +
  scale_size(name="-Log10 Pvalue") +
  theme_bw() + facet_grid(.~cluster_a,scale="free_x") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.text=element_text(size=14, colour = "black"),
        axis.text.x = element_text(angle = 90, hjust = 1),
        axis.text.y = element_text(size=12, colour = "black"),
        axis.title=element_blank(),
        panel.border = element_rect(size = 0.7, linetype = "solid", colour = "black"))


ggsave(filename=file.path(outdir,paste(samplename,".receptor_ligand.significant.dotplot2.pdf",sep="")), p2, width=length(pvs)/4+2, height=8)
ggsave(filename=file.path(outdir,paste(samplename,".receptor_ligand.significant.dotplot2.png",sep="")), p2, width=length(pvs)/4+2, height=8, type="cairo-png")

## heatmap
score.data = log2(mat[top20.indices,]+1)
pvs.data = matrix(rep("",ncol(score.data)*nrow(score.data)),ncol = ncol(score.data))
pvs.data[pvs[top20.indices,]<0.05] = "*"
score.data = t(score.data)
pvs.data = t(pvs.data)

col_labels = scores$interacting_pair[top20.indices]

pdf(file.path(outdir,paste(samplename,".receptor_ligand.significant.heatmap.pdf",sep="")), width=4, height=n)
pheatmap(score.data, scale='none', cluster_cols = F, cluster_rows = F, labels_col = col_labels,fontsize=15,
	color = colorRampPalette(colors = c("white","red"))(100), display_numbers=pvs.data)
dev.off()
png(file.path(outdir,paste(samplename,".receptor_ligand.significant.heatmap.png",sep="")), width=4*200, height=n*200, type="cairo-png")
pheatmap(score.data, scale='none', cluster_cols = F, cluster_rows = F, labels_col = col_labels,fontsize=15,
	color = colorRampPalette(colors = c("white","red"))(100), display_numbers=pvs.data)
dev.off()


scores.out = scores[,-c(1,10)]
scores.out$signficant_clusters = pvs_count
scores.out = scores.out[,c(1:9,ncol(scores.out),10:(ncol(scores.out)-1))]
pvalues.out = pvalues[,-c(1,10)]
pvalues.out$signficant_clusters = pvs_count
pvalues.out = pvalues.out[,c(1:9,ncol(pvalues.out),10:(ncol(pvalues.out)-1))]

write.table(scores.out, file=file.path(outdir,paste(samplename,".receptor_ligand.scores.xls",sep="")),quote=F,sep="\t",row.names=F)
write.table(pvalues.out, file=file.path(outdir,paste(samplename,".receptor_ligand.pvalues.xls",sep="")),quote=F,sep="\t",row.names=F)

all.pvalue.melt = melt(pvs,value.name="pvalue", variable.name="clusters")
all.pvalue.melt$interacting_pair = rep(pvalues$interacting_pair,ncol(pvs))
all.score.melt = melt(mat,value.name="score",variable.name="clusters")
all.score.melt$interacting_pair = rep(scores$interacting_pair,ncol(mat))
all.score.melt$partner_a = rep(scores$partner_a,ncol(mat))
all.score.melt$partner_b = rep(scores$partner_b,ncol(mat))
all.score.melt$gene_a = rep(scores$gene_a,ncol(mat))
all.score.melt$gene_b = rep(scores$gene_b,ncol(mat))
if(sum(ann_plot)>0){
	all.score.melt$secreted = rep(scores$secreted,ncol(mat))
	all.score.melt$receptor_a = rep(scores$receptor_a,ncol(mat))
	all.score.melt$receptor_b = rep(scores$receptor_b,ncol(mat))
	all.score.melt$is_integrin = rep(scores$is_integrin,ncol(mat))
}
all.score.melt = all.score.melt[,c(3,1,4:ncol(all.score.melt),2)]
score_pvalues = merge(all.score.melt, all.pvalue.melt)
#score_pvalues = subset(score_pvalues, pvalue<pval.th)
write.table(score_pvalues, file=file.path(outdir,paste(samplename,".receptor_ligand.cluster.score_pvalue.xls",sep="")),quote=F,sep="\t",row.names=F)
write.table(data.frame(cluster=rownames(sig_count),sig_count,check.names=F),file=file.path(outdir,paste(samplename,".clusters.significant_paris.xls",sep="")),quote=F,sep="\t",row.names=F)


