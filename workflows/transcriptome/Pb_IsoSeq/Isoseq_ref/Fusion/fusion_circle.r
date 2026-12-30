library(circlize)
in_file <- commandArgs(TRUE)[1]
hrds_file <- commandArgs(TRUE)[2]
out_dir <- commandArgs(TRUE)[3]
#in_file="fusion_circos_prep"
#hrds_file="/home/transcriptome/Database/genome/Human_38.85/DNA/hg19.txt"
#out_dir="."

#get chr length
hrds=read.table(hrds_file,head=F)
hrds_chr=gsub(">","",hrds[,1])
hrds_length=as.numeric(as.character(gsub("/len=","",hrds[,2])))
chr_length=data.frame(chr=hrds_chr,length=hrds_length)

fusion=read.table(in_file,head=T)

#sort by chr and start
temp <- fusion[order(fusion$chr),]
fusion <- temp[order(as.numeric(as.character(temp$chr)),temp$start),]
#get no duplicated gene 
gene <- fusion[!duplicated(fusion[,c(2,3,4)]),]
#get frequency of each gene used by fusion gene
fusion$freq=0
fusion$cex=0
for (i in 1:length(gene$gene)){
	gene_freq=length(fusion[fusion$chr==gene[i,2]&fusion$start==gene[i,3]&fusion$gene==gene[i,4],4])
	fusion[fusion$chr==gene[i,2]&fusion$start==gene[i,3]&fusion$gene==gene[i,4],6]=c(1:gene_freq)
}

#obtain gene number of every chr
gene_num <- as.data.frame(table(fusion$chr))
temp <- gene_num[order(gene_num$Var1),]
gene_num <- temp[order(as.numeric(as.character(temp$Var1))),]
chr=as.character(gene_num$Var1)
chr_length=merge(data.frame(chr=chr),chr_length)
temp <- chr_length[order(chr_length$chr),]
chr_length <- temp[order(as.numeric(as.character(chr_length$chr))),]
chr_length$perc=chr_length$length/sum(chr_length$length)*100
chr_length[chr_length$perc<0.1,3]=0.1

######################################################################
##pdf format
######################################################################
#global set
circos.clear()
pdf(paste(out_dir,"fusion_circos.pdf",sep="/"),height=100,width=100)
par(mar =c(1, 1, 1, 1), lwd = 0.1, cex = 1)
circos.par(start.degree=90,track.margin=c(0.015,0.015),gap.degree=1.8,cell.padding=c(0,0,0,0))

#fisrt circle chromosome name
circos.initialize(factors= factor(chr ,levels=chr), xlim =cbind(0,c(chr_length$length)),sector.width=chr_length$perc)
circos.trackPlotRegion(track.index = 1, ylim =c(0,1), track.height = 0.08, panel.fun = function(x, y) {
	xlim = get.cell.meta.data("xlim")
	sector.index = get.cell.meta.data("sector.index")
	circos.text(mean(xlim), 1, sector.index, labels=sector.index, cex=7, facing = "clockwise",niceFacing=TRUE)
}, bg.border =NA)

#mean(xlim), 1, sector.index, labels=sector.index, cex=10, facing = "inside",niceFacing=TRUE
#mean(xlim), 1, labels = chr, facing = "clockwise", niceFacing = TRUE, cex=0.3

#second circle freq and axis
point_col=c("red","orange","gray","green","blue","purple")
circos.genomicTrackPlotRegion(ylim =c(0,max(fusion$freq)+2),bg.border= NA,track.height = 0.12)
circos.trackPlotRegion(track.index = 2, panel.fun = function(x, y) {
	xlim = get.cell.meta.data("xlim")
        sector.index = get.cell.meta.data("sector.index")
        gene_in_sector=fusion[fusion$chr==sector.index,4]
        gene_position=fusion[fusion$chr==sector.index,3]
        gene_freq=fusion[fusion$chr==sector.index,6]
	gene_score=fusion[fusion$chr==sector.index,5]
	#points
	for (i in 1:length(gene_position)){
		circos.points(gene_position[i],gene_freq[i],cex=max(fusion$freq)*(-0.0126)+3.735,pch=21,col="white",bg=point_col[gene_score[i]+1])
	}
	circos.yaxis(sector.index=sector.index,labels.cex=2,tick.length=0.3)
	#axis
	major_ticks_at=c(0:ceiling(xlim[2]/100000000))*100000000
        major_ticks_labels=c(0:ceiling(xlim[2]/100000000))*100
        circos.axis(h=max(fusion$freq)+2,major.at=major_ticks_at,labels=major_ticks_labels,labels.cex=4,minor.ticks=9,major.tick.percentage=0.1,labels.niceFacing=TRUE)
},bg.border ="gray")

#third circle gene name
#circos.genomicTrackPlotRegion(ylim =c(0,1),bg.border= NA,track.height = 0.01)
#circos.trackPlotRegion(track.index = 3, panel.fun = function(x, y) {
        #sector.index = get.cell.meta.data("sector.index")
        #gene_in_sector=gene[gene$chr==sector.index,4]
        #gene_position=gene[gene$chr==sector.index,3]
        #for(i in 1:length(gene_in_sector)){
        #circos.text(gene_position[i], 1, sector.index, labels=gene_in_sector[i], cex=0.1, facing = "clockwise",niceFacing=TRUE)
        #}
#},bg.border ="NA")

#fourth circle chr rainbow rect
circos.genomicTrackPlotRegion(ylim =c(0,1),bg.border= NA,track.height = 0.1)
col=rainbow(length(chr))
circos.trackPlotRegion(track.index = 3, panel.fun = function(x, y) {
	xlim = get.cell.meta.data("xlim")
	ylim = get.cell.meta.data("ylim")
	sector.index = get.cell.meta.data("sector.index")
	#plot chr_area
	circos.rect(xleft=xlim[1], ybottom=ylim[1], xright=xlim[2], ytop=1, sector.index =sector.index,border = NA,col=col[get.cell.meta.data("sector.numeric.index")])
}, bg.border =NA)

#link fusion gene
isoform=fusion[!duplicated(fusion[,1]),1]
for (isoform_name in isoform){
	isoform_pair=fusion[fusion$isoform==isoform_name,]
	circos.link(isoform_pair[1,2],isoform_pair[1,3], isoform_pair[2,2],isoform_pair[2,3], col=col[which(chr==isoform_pair[1,2])])
}

#add legend
legend_label=c("Score0","Score1","Score2","Score3","Score4","Score5")
legend("topright",legend=legend_label,pch=16,col=point_col,bty="o",title="Map Quality",pt.cex=10,cex=8)
dev.off()

#################################################
#png format
#################################################
circos.clear()

fusion$cex=0
for (i in 1:length(gene$gene)){
        gene_freq=length(fusion[fusion$chr==gene[i,2]&fusion$start==gene[i,3]&fusion$gene==gene[i,4],4])
        fusion[fusion$chr==gene[i,2]&fusion$start==gene[i,3]&fusion$gene==gene[i,4],7]=c(1:gene_freq)*0.02+0.4
}

png(paste(out_dir,"fusion_circos.png",sep="/"),height=1000,width=1000)
par(mar =c(0.8, 0.8, 0.8, 0.8), lwd = 1.6, cex = 1)
circos.par(start.degree=90,track.margin=c(0.015,0.015),gap.degree=1.8,cell.padding=c(0,0,0,0))

#fisrt circle chromosome name
circos.initialize(factors= factor(chr ,levels=chr), xlim =cbind(0,c(chr_length$length)),sector.width=chr_length$perc)
circos.trackPlotRegion(track.index = 1, ylim =c(0,1), track.height = 0.08, panel.fun = function(x, y) {
	xlim = get.cell.meta.data("xlim")
	sector.index = get.cell.meta.data("sector.index")
	circos.text(mean(xlim), 1, sector.index, labels=sector.index, cex=0.6, facing = "clockwise",niceFacing=TRUE)
}, bg.border =NA)

#mean(xlim), 1, sector.index, labels=sector.index, cex=1.2, facing = "inside",niceFacing=TRUE
#second circle freq and axis
point_col=c("red","orange","gray","green","blue","purple")
circos.genomicTrackPlotRegion(ylim =c(0,max(fusion$freq)+2),bg.border= NA,track.height = 0.12)
circos.trackPlotRegion(track.index = 2, panel.fun = function(x, y) {
	xlim = get.cell.meta.data("xlim")
        sector.index = get.cell.meta.data("sector.index")
        gene_in_sector=fusion[fusion$chr==sector.index,4]
        gene_position=fusion[fusion$chr==sector.index,3]
        gene_freq=fusion[fusion$chr==sector.index,6]
	gene_score=fusion[fusion$chr==sector.index,5]
	#points
	for (i in 1:length(gene_position)){
		circos.points(gene_position[i],gene_freq[i],cex=max(fusion$freq)*(-0.012)+0.73,pch=21,col="white",bg=point_col[gene_score[i]+1])
	}
	circos.yaxis(sector.index=sector.index,labels.cex=0.2,tick.length=0.3)
	#axis
	major_ticks_at=c(0:ceiling(xlim[2]/100000000))*100000000
        major_ticks_labels=c(0:ceiling(xlim[2]/100000000))*100
        circos.axis(h=max(fusion$freq)+2,major.at=major_ticks_at,labels=major_ticks_labels,labels.cex=0.4,minor.ticks=9,major.tick.percentage=0.1,labels.niceFacing=TRUE)
},bg.border ="gray")

#third circle gene name
#circos.genomicTrackPlotRegion(ylim =c(0,1),bg.border= NA,track.height = 0.01)
#circos.trackPlotRegion(track.index = 3, panel.fun = function(x, y) {
        #sector.index = get.cell.meta.data("sector.index")
        #gene_in_sector=gene[gene$chr==sector.index,4]
        #gene_position=gene[gene$chr==sector.index,3]
        #for(i in 1:length(gene_in_sector)){
        #circos.text(gene_position[i], 1, sector.index, labels=gene_in_sector[i], cex=0.1, facing = "clockwise",niceFacing=TRUE)
        #}
#},bg.border ="NA")

#fourth circle chr rainbow rect
circos.genomicTrackPlotRegion(ylim =c(0,1),bg.border= NA,track.height = 0.1)
col=rainbow(length(chr))
circos.trackPlotRegion(track.index = 3, panel.fun = function(x, y) {
	xlim = get.cell.meta.data("xlim")
	ylim = get.cell.meta.data("ylim")
	sector.index = get.cell.meta.data("sector.index")
	#plot chr_area
	circos.rect(xleft=xlim[1], ybottom=ylim[1], xright=xlim[2], ytop=1, sector.index =sector.index,border = NA,col=col[get.cell.meta.data("sector.numeric.index")])
}, bg.border =NA)

#link fusion gene
isoform=fusion[!duplicated(fusion[,1]),1]
for (isoform_name in isoform){
	isoform_pair=fusion[fusion$isoform==isoform_name,]
	circos.link(isoform_pair[1,2],isoform_pair[1,3], isoform_pair[2,2],isoform_pair[2,3], col=col[which(chr==isoform_pair[1,2])])
}
circos.clear()

#add legend
legend_label=c("Score0","Score1","Score2","Score3","Score4","Score5")
legend("topright",legend=legend_label,pch=1,col=point_col,bty="o",title="Map Quality",pt.cex=1.2,cex=1.2)
dev.off()
