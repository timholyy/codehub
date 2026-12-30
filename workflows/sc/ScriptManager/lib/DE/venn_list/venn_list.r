#!/public/opt/bin/R-3.2.0/bin/Rscript

argv <- commandArgs(TRUE)
if(length(argv)<1){
	cat("\nUsage:\n\tRscript /home/R05/script/venn_list.R [file1 file2 file3 ...] outdir\n\t(2< file count < 5)\n")
	quit()
	n

	cat("\n")
}
#argv <- c("F133_1" ,"F133_2"  ,"F133_3"  )
library(VennDiagram)
library(data.table)

data_list=list()
outdir=argv[length(argv)]
print(outdir)
argv=argv[-length(argv)]
categ=c()
name=c()
for (file in argv){
	if(file.info(file)[1]>0){
		file_data=read.table(file,head=F)
		categ=c(categ,file)
		file=sub(".list","",file)
		name=c(name,file)
		data_list[[file]]=as.character(file_data[,1])
	}else{
		next
	}
}


f2 <- c("deepskyblue3", "firebrick3")
f3 <- c("firebrick3", "limegreen", "deepskyblue3")
f4 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1")
f5 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple")
f <- list(f2, f3, f4, f5)


p <- venn.diagram(x = data_list, 
             category =categ, 
             filename = NULL, 
             reverse = TRUE, 
             lty = "blank",
             margin = 0.1, 
             fill = f[[length(data_list) - 1]], 
             cat.cex = 1,
             cex = 0.9,
             sub.cex = 0.7,
             alpha = 0.6,
)
pdf(paste(outdir,"/",paste( c(name,"venn.pdf"),collapse="__"),sep=""))
grid.draw(p)
dev.off()

png(paste(outdir,"/",paste( c(name,"venn.png"),collapse="__"),sep=""))
grid.draw(p)
dev.off()

