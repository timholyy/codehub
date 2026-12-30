#!/usr/bin/Rscript

Args <- commandArgs(TRUE)
#Args=c("files",0.01)

if(length(Args)==0){
	cat("\n\tUSAGE:\n")
	cat("\tRscript circlize_DESeq.R <files> <font_size> <sample_fontsize>\n")
	cat("\t\t<files>:\n")
	cat("\t\t\tExample:\n")
	cat("\t\t\tM_vs_N	reads_count.M_vs_N.DESeq.DE_results\n")
	cat("\t\t\tM_vs_T	reads_count.M_vs_T.DESeq.DE_results\n")
	cat("\t\t\tN_vs_T	reads_count.N_vs_T.DESeq.DE_results\n")
	cat("\t\t<font_size>: [Optional] numeric,regulate size of gene name , no gene name showed if()<0.05, font size of gene name may be >0.05;\n\n")
	cat("\t\t<sample_fontsize>: [Optional], showed font size scaling  of sample, default 1\n")
	quit()
	n
}

if(length(Args)>1){
	Font_size=as.numeric(Args[2])
	sample_fontsize=as.numeric(Args[3])
}else{
	Font_size=0.03
	sample_fontsize=0.3
}
if(Font_size==0){
	cat("\nError:Font_size need to be > 0.04\n\n")
	q()
	n
}
cat("\nFont_size:")
cat(Font_size)
cat("\n")
DEGs=list()

#================================
# define data frame for plot
#================================
library(circlize)

file=read.table(Args[1],sep="\t",head=F)

  df=data.frame()
for(i in rownames(file)){
	compare=as.character(file[i,1])
	exp=read.table(as.character(file[i,2]),head=T,row.names=1,quote="")
	DEG=subset(exp,pval<0.05)
	up=subset(DEG,(log2FoldChange>1))
	down=subset(DEG,(log2FoldChange<(-1)))
	gene=c(rownames(up),rownames(down))
	arc=rep(compare,length(gene))
	logfc=exp[gene,"log2FoldChange"]
	df=rbind(df,data.frame(arc=arc,gene=gene,logFC=as.character(logfc)))
}

  # replace inf and -inf to max(min) logFC
  inf=as.numeric(as.character(df$logFC))
  inf[inf<(-99)]=min(inf[inf>(-99)])
  inf[inf>(99)]=max(inf[inf<99])
  df$logFC=inf
  for(i in levels(df$arc)) {
	df[df$arc==i,"x"]=c(1:dim(df[df$arc==i,])[1])
 } 

 # defined color for arc relatived to each compare
 i=0
 col=c()
 for(l in levels(df$arc)){
	i=i+1
	if(i>3){i=i-3}
	col[l]=rep(rainbow(3),length(levels(df$arc)))[i]
 }
 


 
 
 
#================================
# Start
#================================

 
#添加图层 


pdf("DEG_circle.pdf")
par(mar = c(5, 5, 5, 5))
circos.par("track.height" = 0.1)
circos.par(cell.padding = c(0.02, 0, 0.02, 0))

#环形图图层初始化
for(i in levels(df$arc)) {
	df[df$arc==i,"x"]=c(1:dim(df[df$arc==i,])[1])
}

circos.initialize(factors = df$arc, x =df$x)

#添加DESeq分组名字
i=0
col=c()
for(l in levels(df$arc)){
	i=i+1
	if(i>3){i=i-3}
	col[l]=rep(rainbow(3),length(levels(df$arc)))[i]
}
track_height=0.22
if(Font_size>0.1){
	track_height=0.3
}
#facing = c("inside", "outside", "reverse.clockwise", "clockwise","downward", "bending", "bending.inside", "bending.outside")
circos.trackPlotRegion(factors = df$arc,track.height = 0.1, bg.border = NA,ylim=c(min(as.numeric( df$logFC)),max(as.numeric( df$logFC))),panel.fun = function(x, y) {circos.text(mean(get.cell.meta.data("xlim")),max(as.numeric( df$logFC)), facing="bending",niceFacing = TRUE, cex=sample_fontsize,get.cell.meta.data("sector.index"),col=col[get.cell.meta.data("sector.index")])})
#建立柱状图的轨道
circos.trackPlotRegion(factors = df$arc,track.height = 0.1, bg.border = NA,ylim=c(min(as.numeric( df$logFC)),max(as.numeric( df$logFC))))

#添加坐标轴

#各个扇形的名字
le=get.all.sector.index()
#轨道名称
track.index=get.cell.meta.data("track.index")

#添加坐标轴,画柱状图

for(i in c(1:length(col))){
	#i=1
	labels=as.character(df$gene[df$arc==le[i]])
	print(paste(i,":",length(labels)))
	xmin=get.cell.meta.data("cell.xlim", le[i],track.index=track.index)[1]
	xmax=get.cell.meta.data("cell.xlim", le[i],track.index=track.index)[2]
	#添加横坐标轴
	circos.axis(sector.index = le[i], h = "top",direction = "outside", labels = labels, 	major.at =c(1:length(labels)),minor.ticks = 0,labels.facing = "reverse.clockwise",labels.cex=Font_size)
	#col=rainbow(length(levels(df$arc)))[i])

	#画柱状图
	#lty柱状图边界线类型 可选solid dashed等等
	for(j in c(1:length(labels))){
	#for(j in c(1:100)){
		x=j
		y=df[(df$arc==le[i])&(df$gene==labels[j]),"logFC"]
		if(y>0){col="red"}else{col="green"}
		circos.rect(x-0.3, 0, x+0.3, y, sector.index = le[i], 
				track.index = track.index, col = col, border = "white", 
				lty = 0, lwd = 0.01)
	}
}

#相同的基因相连
color=list()
col=rainbow(length(levels(df$arc))*length(levels(df$arc)))

ii=0
for(i in levels(df$arc)){
	for(j in levels(df$arc)){
		{ii=ii+1
		color[[i]][[j]]=col[ii]}
	}
}
gene=levels(df$gene)


for(i in gene){
	linkdata=rownames(df[df$gene==i,c(1,3)])
	if(length(linkdata)>1){
		for(a in c(1:(length(linkdata)-1))){
			part1=as.character(df[linkdata[a],1])
			point1=as.numeric(df[linkdata[a],4])+c(-0.2,0.2)
			for(b in c((a+1):length(linkdata))){
				part2=as.character(df[linkdata[b],1])
				point2=as.numeric(df[linkdata[b],4])+c(-0.2,0.2)
				circos.link(part1,point1,part2,point2,col=rgb((col2rgb(color[[part1]][[part2]]))[,1][1]/255,(col2rgb(color[[part1]][[part2]]))[,1][2]/255,(col2rgb(color[[part1]][[part2]]))[,1][3]/255,0.5),border=NA,arr.width = arr.length/2)
				#}
			}
		}
	}
}

dev.off()


