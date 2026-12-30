library(jsonlite)
library(optparse)

option_list <- list(
        make_option(c("-n", "--stat"), help="newTranscript.stat.txt"),
	make_option(c("-s", "--summary"), help="annotation.summary.xls"),
        make_option(c("-o", "--outdir"), help="output directory, default %default", default=".")
)
opt <- parse_args(OptionParser(option_list=option_list))

Pie = function(df){
	data = df
	n = 0
	allLis <- list()
        for (id in rownames(data)){
		#data["i",]
		xy <- list(name=id,y=data[id,])
		lis <- list(xy)
		if(n == 0){
			allLis <- c(lis)
		}else{
			allLis <- c(allLis,lis)
		}
		n <- n+1
        }
	return(allLis)
}

Bar = function(df){
	data = df
	m = 0
	barlis <- list()
	for (type in rownames(data)){
		if(type == "In all database"){next}
		bar <- list(type,data[type,1])
		if(m == 0){
			barlis <- list(bar)
		}else{
			barlis <- c(barlis,list(bar))
		}
		m <- m+1
	}
	return(barlis)
}

newTrans_df <-read.table(opt$stat, header=F, stringsAsFactors=F, check.names=F, sep="\t",row.names=1)
nt <- Pie(newTrans_df)
annoStat_df <- read.table(opt$summary,header=T,stringsAsFactors=F, check.names=F, sep="\t",row.names=1)
astat <- Bar(annoStat_df)
all <- list(pie_plot=nt,bar_plot=astat)
plotdata <- list(plot_data=all)
output<-toJSON(plotdata,auto_unbox = TRUE,pretty = TRUE)
cat(output, file = paste(opt$outdir,"data.json",sep="/"), fill = FALSE, labels = NULL, append = FALSE)

