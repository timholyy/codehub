#!/public/opt/bin/R-3.2.0/bin/Rscript
library(VennDiagram)
library(data.table)


usage <- function(){
  cat("\nUSAGE:\n")
  cat("   Rscript $0 out_prefix=flag samples=s1,s2,s3 area=a1,a2,a3,a12,a13,a23,a123\n\n")

}

parameters <- function(Args=c()){
	if ( length(Args) == 3 ) {
        for (i in c(1:length(Args))) {
                if(grepl("samples=",Args[i])) {
                        samples=unlist(strsplit(Args[i],"samples="))[2]

                }else if(grepl("area=",Args[i])) {
                        area=unlist(strsplit(Args[i],"area="))[2]
                }else if(grepl("flag=",Args[i])) {
                        flag=unlist(strsplit(Args[i],"flag="))[2]
                }
        }
	}else{
        usage()
	}
    re=list(samples=samples,area=area,flag=flag)
    return(re)
}

Args=commandArgs(trailingOnly = TRUE)
#Args=c("samples=B1,B2,B3,B4,B5","area=28733754,29509263,26074566,33465215,34189853,24376469,21508280,25384811,25631139,21182467,27345741,27629538,22854256,21844652,28751430,20621449,23891444,23971887,21161171,21035906,24694785,21008553,20923252,26725192,21511630,20526712,20477819,23656592,20870499,20827288,20416126")
#Args=c("flag=P1","samples=P1,P2,P3","area=31644102,28996815,28134958,26395178,25989549,25344993,24859409")
if(length(Args)!=3){
        usage()
        quit()
}
paramaters=parameters(Args)
samples=unlist(strsplit(paramaters$samples,","))
area=as.numeric(unlist(strsplit(paramaters$area,",")))







f2 <- c("deepskyblue3", "firebrick3")
f3 <- c("firebrick3", "limegreen", "deepskyblue3")
f4 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1")
f5 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple")
f <- list(f2, f3, f4, f5)

pdf(paste(paramaters$flag,"pdf",sep="."))
if(length(samples) == 2){
    venn.plot <- draw.pairwise.venn(
        area1 = area[1],
        area2 = area[2],
        cross.area = area[3],
        category = samples,
        fill = f[[1]],
        reverse = TRUE,
        lty = "blank",
        margin = 0.3,
        cat.cex = 1,
        cex = 0.9,
        #ext.text = F,
        sub.cex = 0.7,
        alpha = 0.5,
    )
    dev.off()
}
if(length(samples) == 3){
    venn.plot <- draw.triple.venn(
        area1 = area[1],
        area2 = area[2],
        area3 = area[3],
        n12 = area[4],
        n13 = area[5],
        n23 = area[6],
        n123 = area[7],
        category = samples,
        fill = f[[2]],
        reverse = TRUE,
        lty = "blank",
        margin = 0.3,
        cat.cex = 1,
        cex = 0.9,
        sub.cex = 0.7,
        alpha = 0.5,
    )
    dev.off()
}
if(length(samples) == 4){
    venn.plot <- draw.quad.venn(
        area1 = area[1],
        area2 = area[2],
        area3 = area[3],
        area4 = area[4],
        n12 = area[5],
        n13 = area[6],
        n14 = area[7],
        n23 = area[8],
        n24 = area[9],
        n34 = area[10],
        n123 = area[11],
        n124 = area[12],
        n134 = area[13],
        n234 = area[14],
        n1234 = area[15],
        category = samples,
        fill = f[[3]],
        reverse = TRUE,
        lty = "blank",
        margin = 0.3,
        cat.cex = 1,
        cex = 0.9,
        sub.cex = 0.7,
        alpha = 0.5,
    )
    dev.off()
}
if(length(samples) == 5){
    venn.plot <- draw.quintuple.venn(
        area1 = area[1],
        area2 = area[2],
        area3 = area[3],
        area4 = area[4],
        area5 = area[5],
        n12 = area[6],
        n13 = area[7],
        n14 = area[8],
        n15 = area[9],
        n23 = area[10],
        n24 = area[11],
        n25 = area[12],
        n34 = area[13],
        n35 = area[14],
        n45 = area[15],
        n123 = area[16],
        n124 = area[17],
        n125 = area[18],
        n134 = area[19],
        n135 = area[20],
        n145 = area[21],
        n234 = area[22],
        n235 = area[23],
        n245 = area[24],
        n345 = area[25],
        n1234 = area[26],
        n1235 = area[27],
        n1245 = area[28],
        n1345 = area[29],
        n2345 = area[30],
        n12345 = area[31],
        category = samples,
        fill = f[[4]],
        reverse = TRUE,
        lty = "blank",
        margin = 0.3,
        cat.cex = 1,
        cex = 0.9,
        sub.cex = 0.7,
        alpha = 0.5,
    )
    dev.off()
}
png(paste(paramaters$flag,"png",sep="."))
grid.draw(venn.plot)
dev.off()

