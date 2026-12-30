#!/public/opt/bin/R-3.2.0/bin/Rscript

argv <- commandArgs(TRUE)
if(length(argv)<1){
	cat("\nUsage:\n\tRscript /home/R05/script/venn_list.R file1 file2 file3 ... \n\t(2< file count < 5)\n")
	quit()
	n

	cat("\n")
}
#argv <- c("F133_1" ,"F133_2"  ,"F133_3"  )
library(VennDiagram)
library(data.table)

data_list=list()
for (file in argv){
	file_data=read.table(file,head=F)
	data_list[[file]]=as.character(file_data[,1])
}


f2 <- c("deepskyblue3", "firebrick3")
f3 <- c("firebrick3", "limegreen", "deepskyblue3")
f4 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1")
f5 <- c("firebrick3", "limegreen", "deepskyblue3", "sienna1", "mediumpurple")
f <- list(f2, f3, f4, f5)

pdf(paste( c(argv,"venn.pdf"),collapse="__"))

p <- venn.diagram(x = data_list, 
             category =argv, 
             filename = NULL, 
             reverse = TRUE, 
             lty = "blank",
             margin = 0.3, 
             fill = f[[length(data_list) - 1]], 
             cat.cex = 1,
             cex = 0.9,
             sub.cex = 0.7,
             alpha = 0.6,
)
grid.draw(p)
dev.off()

png(paste( c(argv,"venn.png"),collapse="__"))
grid.draw(p)
dev.off()


