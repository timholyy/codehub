library(jsonlite)
library(optparse)

option_list <- list(
        make_option(c("-i", "--infile"), help="fpkm"),
        make_option(c("-o", "--outdir"), help="output directory, default %default", default=".")
)
opt <- parse_args(OptionParser(option_list=option_list))

options(digits=2)

Density = function(df){
        data <- df[apply(df,1,any),]
        data <- log10(data)
	n = 0
	allLis <- list()
        for (name in colnames(data)){
		d <- data[[name]]
                den <- density(d)
                idx <- seq(1,length(den$x),2)
		xy <- list(x=den$x[idx],y=den$y[idx])
		lis <- list(xy)
		names(lis) <- c(name)
		if(n == 0){
			allLis <- c(lis)
		}else{
			allLis <- c(allLis,lis)
		}
		n <- n+1
        }
	return(allLis)
}

fpkm = function(df){
	allfpkm <- list()
	data <- df
	m = 0
	for (name in colnames(data)){
		d <- log10(data[[name]]+1)
		fpkmidx <- seq(1,length(d),20)
		sort_d <- sort(d)
		fpkm_d <- sort_d[fpkmidx]
		tmp <- list(x=name,y=fpkm_d)
		lis <- list(tmp)
		if(m == 0){
			allfpkm <- c(lis)
		}else{
			allfpkm <- c(allfpkm,lis)
		}
		m <- m +1
	}
	return(allfpkm)
}

df <- read.table(opt$infile,sep = "\t", header = T, stringsAsFactors = F,check.names = F, quote = "", row.names = 1)
all <- Density(df)
FPKM <- fpkm(df)
den <- list(fpkm_density=all,fpkm_density_violin=FPKM)
ouput<-toJSON(den,auto_unbox = TRUE,pretty = TRUE)
cat(ouput, file = paste(opt$outdir,"data.json",sep="/"), fill = FALSE, labels = NULL, append = FALSE)

