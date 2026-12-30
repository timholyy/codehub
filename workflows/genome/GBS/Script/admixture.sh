#!/bin/bash

vcf=$1
vcftools --vcf ${vcf} --plink --out filter
plink --noweb --file filter --geno 0.25 --maf 0.05 --make-bed --out filter
awk 'NR==FNR{a[$1]=$2;next}{print $1,a[$2]}' ../pop_map filter.fam  > pop_map
seq 1 6 | /PERSONALBIO/work/genome/g00/software/local/bin/rush '/PERSONALBIO/work/genome/g00/software/local/bin/admixture -j8 --cv filter.bed {} | tee log{}.out'
grep -h CV log*.out | awk '{match($0,/K=(.*)\): (.*)/,a);print a[1]"\t"a[2]}' | sort -nk1 | sed '1i\\K\tCV_error' > CV_for_plot

[ -e Admixture_plot.R ] && rm -f Admixture_plot.R
cat <<'EOF' >> Admixture_plot.R
library(ggplot2)
library(pophelper)

args <- commandArgs(TRUE)
if (length(args) != 3) {
    print("Usage: Rscript Admixture_plot.R ./Q pop_map CV_for_plot")
    quit()
}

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
    "kelly_22"=c("#F2F3F4","#222222","#F3C300","#875692","#F38400","#A1CAF1","#BE0032","#C2B280","#848482","#008856","#E68FAC","#0067A5","#F99379","#604E97","#F6A600","#B3446C","#DCD300","#882D17","#8DB600", "#654522","#E25822","#2B3D26"),
    "liusy_4"=c("#E69F00","#56B4E9","#CC79A7","#FF6A6A")
    )

alist = list.files(args[1], full.names=TRUE)
qlist = readQ(alist)
labset = read.table(args[2], header=F, stringsAsFactors=F)
colnames(labset) = c("ind","pop")
labset = labset[,2,drop=FALSE]  #

p1 = plotQ(qlist[c(3:10,2)],imgoutput="join",sortind="all",sharedindlab=F,grplab=labset,selgrp="pop",ordergrp=T,grplabsize=2,showindlab=F,basesize=6,showlegend=F,height=1.1,width=10,
splab=c("K=2","K=3","K=4","K=5","K=6","K=7","K=8","K=9","K=10"),
outputfilename="K10",imgtype="png",clustercol=clist$cb_paired_12,showdiv = F,panelspacer = 0.05,exportplot=T,exportpath=getwd(),
pointsize=6, linesize=7, linealpha=0.2,pointcol="white", grplabpos=0.5, linepos=0.5, grplabheight=0.75,barbordercolour="white", barbordersize=0.2,sppos="right",
)

p2 = plotQ(qlist[c(3:10,2)],imgoutput="join",sortind="all",sharedindlab=F,grplab=labset,selgrp="pop",ordergrp=T,grplabsize=2,showindlab=F,basesize=6,showlegend=F,height=1.1,width=10,
splab=c("K=2","K=3","K=4","K=5","K=6","K=7","K=8","K=9","K=10"),
outputfilename="K10",imgtype="pdf",clustercol=clist$cb_paired_12,showdiv = F,panelspacer = 0.05,exportplot=T,exportpath=getwd(),
pointsize=6, linesize=7, linealpha=0.2,pointcol="white", grplabpos=0.5, linepos=0.5, grplabheight=0.75,barbordercolour="white", barbordersize=0.2,sppos="right",
)

p3 = plotQ(qlist[c(3:5)],imgoutput="join",sharedindlab=T,grplab=labset,selgrp="pop",ordergrp=T,grplabsize=1.5,showindlab=F,basesize=6,showlegend=F,height=1.5,width=8,
splab=c("K=2","K=3","K=4"),
outputfilename="K4",imgtype="png",clustercol=clist$liusy_4,showdiv = F,panelspacer = 0.05,exportplot=T,exportpath=getwd(),
pointsize=6, linesize=7, linealpha=0.2,pointcol="white", grplabpos=0.5, linepos=0.5, grplabheight=0.75,barbordercolour="white", barbordersize=0.2
)

p4 = plotQ(qlist[c(3:5)],imgoutput="join",sharedindlab=T,grplab=labset,selgrp="pop",ordergrp=T,grplabsize=1.5,showindlab=F,basesize=6,showlegend=F,height=1.5,width=8,
splab=c("K=2","K=3","K=4"),
outputfilename="K4",imgtype="pdf",clustercol=clist$liusy_4,showdiv = F,panelspacer = 0.05,exportplot=T,exportpath=getwd(),
pointsize=6, linesize=7, linealpha=0.2,pointcol="white", grplabpos=0.5, linepos=0.5, grplabheight=0.75,barbordercolour="white", barbordersize=0.2
)

########################################    Plot CV error   ###############################################

cv <- read.table(args[3], header=T, stringsAsFactors=F)
p5 = ggplot(data = cv, mapping = aes(x = K, y = CV_error)) + geom_line(size = 1, color = 'steelblue') + geom_point(size = 2.5, shape = 21, colour = "black", fill = 'darkred') + xlab("K value") + ylab("CV value") + ggtitle("Admixture K Estimation") + theme(plot.title = element_text(hjust = 0.5)) + scale_x_discrete(limits = factor(1:10)) 

ggsave('CV.pdf', p5, width=10, height=6.18, device='pdf')
ggsave('CV.png', p5, width=10, height=6.18, dpi = 300, units = "in", device='png')
EOF

mkdir Q 
mv *.Q Q/
/PERSONALBIO/work/genome/g00/software/local/bin/Rscript Admixture_plot.R ./Q pop_map CV_for_plot

