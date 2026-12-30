#!/usr/bin/Rscript
library(ggplot2)
library(ggrepel)
args <- commandArgs(TRUE)
if (length(args) != 2) {
    print("Usage: Rscript PCA_plot.R PCA_data.txt PopA_pca.eigenval")
    quit()
}

data<-read.table(file=args[1],header=T,sep="\t")
data2<-read.table(file=args[2],header=F,sep="\t")
data3<-data2[c(1:(nrow(data2)-1)),]

PC1contri<-round(data3[1]*100/sum(data3),digits=2)
PC3contri<-round(data3[3]*100/sum(data3),digits=2)

xlab<-paste("PC1(",PC1contri,"%)",sep="")
ylab<-paste("PC3(",PC3contri,"%)",sep="")

clist <- list(
    "shiny_19"=c("#1D72F5","#DF0101","#77CE61", "#FF9326","#A945FF","#0089B2","#FDF060","#FFA6B2","#BFF217","#60D5FD","#CC1577","#F2B950","#7FB21D","#EC496F","#326397","#B26314","#027368","#A4A4A4","#610B5E"),
    "strong_17"=c("#11A4C8","#63C2C5","#1D4F9F","#0C516D","#2A2771","#396D35","#80C342","#725DA8","#B62025","#ED2224","#ED1943","#ED3995","#7E277C","#F7EC16","#F8941E","#8C2A1C","#808080"),
    "oceanfive_5"=c("#00A0B0", "#6A4A3C", "#CC333F", "#EB6841", "#EDC951"),
    "keeled_5"=c("#48B098", "#91CB62", "#FFEE3B", "#FB9013", "#FF3C28"),
    "vintage_5"=c("#400F13", "#027368", "#A3BF3F", "#F2B950", "#D93A2B"),
    "muted_5"=c("#46BDDD","#82DDCE","#F5F06A","#F5CC6A","#F57E6A"),
    "teal_5"=c("#CFF09E","#A8DBA8","#79BD9A","#3B8686","#0B486B"),
    "merry_5"=c("#5BC0EB","#FDE74C","#9BC53D","#E55934","#FA7921"),
    "funky_7"=c("#A6CEE3", "#3F8EAA", "#79C360", "#E52829", "#FDB762","#ED8F47","#9471B4"),
    "retro_7"=c("#01948E","#A9C4E2","#E23560","#01A7B3","#FDA963","#323665","#EC687D"),
    "cb_paired_12"=c("#A6CEE3","#1F78B4","#B2DF8A","#33A02C","#FB9A99","#E31A1C","#FDBF6F","#FF7F00","#CAB2D6","#6A3D9A","#FFFF99","#B15928"),
    "cb_set3_12"=c("#8DD3C7","#FFFFB3","#BEBADA","#FB8072","#80B1D3","#FDB462","#B3DE69","#FCCDE5","#D9D9D9","#BC80BD","#CCEBC5","#FFED6F"),
    "morris_10"=c("#4D94CC","#34648A","#8B658A","#9ACD32","#CC95CC","#9ACD32","#8B3A39","#CD6601","#CC5C5B","#8A4500"),
    "wong_8"=c("#000000","#E69F00","#56B4E9","#009E73","#F0E442","#006699","#D55E00","#CC79A7"),
    "krzywinski_12"=c("#006E82","#8214A0","#005AC8","#00A0FA","#FA78FA","#14D2DC","#AA0A3C","#FA7850","#0AB45A","#F0F032","#A0FA82","#FAE6BE"),
    "kelly_22"=c("#F2F3F4","#222222","#F3C300","#875692","#F38400","#A1CAF1","#BE0032","#C2B280","#848482","#008856","#E68FAC","#0067A5","#F99379","#604E97","#F6A600","#B3446C","#DCD300","#882D17","#8DB600", "#654522","#E25822","#2B3D26")
    )



ggplot(data,aes(x=PC1,y=PC3,color=Population)) + 
	geom_point() + 
	labs(x=xlab,y=ylab,title="PCA analysis") + 
	scale_colour_manual(values=clist$shiny_19)+  # c("#E69F00","#56B4E9")
	theme_bw()+
	theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
	theme(plot.title = element_text(hjust = 0.5))+
	stat_ellipse(aes(color = Population), show.legend = FALSE)+
	geom_text_repel(aes(label = Sample, color = Population), size = 3, box.padding = unit(0.5, 'lines'), show.legend = FALSE)

ggsave('PCA_13_sample.png',width=7,height=4)
ggsave('PCA_13_sample.pdf',width=7,height=4)


PC1contri<-round(data3[1]*100/sum(data3),digits=2)
PC2contri<-round(data3[2]*100/sum(data3),digits=2)

xlab<-paste("PC1(",PC1contri,"%)",sep="")
ylab<-paste("PC2(",PC2contri,"%)",sep="")

ggplot(data,aes(x=PC1,y=PC2,color=Population)) +
        geom_point() +
        labs(x=xlab,y=ylab,title="PCA analysis") +
        scale_colour_manual(values=clist$shiny_19)+  # c("#E69F00","#56B4E9")
        theme_bw()+
        theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
        theme(plot.title = element_text(hjust = 0.5))+
        stat_ellipse(aes(color = Population), show.legend = FALSE)+
        geom_text_repel(aes(label = Sample, color = Population), size = 3, box.padding = unit(0.5, 'lines'), show.legend = FALSE)

ggsave('PCA_12_sample.png',width=7,height=4)
ggsave('PCA_12_sample.pdf',width=7,height=4)

PC3contri<-round(data3[3]*100/sum(data3),digits=2)
PC2contri<-round(data3[2]*100/sum(data3),digits=2)

xlab<-paste("PC2(",PC2contri,"%)",sep="")
ylab<-paste("PC3(",PC3contri,"%)",sep="")

ggplot(data,aes(x=PC2,y=PC3,color=Population)) +
        geom_point() +
        labs(x=xlab,y=ylab,title="PCA analysis") +
        scale_colour_manual(values=clist$shiny_19)+  # c("#E69F00","#56B4E9")
        theme_bw()+
        theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
        theme(plot.title = element_text(hjust = 0.5))+
        stat_ellipse(aes(color = Population), show.legend = FALSE)+
        geom_text_repel(aes(label = Sample, color = Population), size = 3, box.padding = unit(0.5, 'lines'), show.legend = FALSE)

ggsave('PCA_23_sample.png',width=7,height=4)
ggsave('PCA_23_sample.pdf',width=7,height=4)
