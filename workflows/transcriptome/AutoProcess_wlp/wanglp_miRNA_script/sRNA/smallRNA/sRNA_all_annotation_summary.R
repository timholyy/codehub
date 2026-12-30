argv <- commandArgs(TRUE)

f <- function(x, unique_or_total){
    ff <- function(xx){
        sum(sapply(xx, function(id) as.numeric(strsplit(id, split = "x")[[1]][2])))
    }
    if(unique_or_total == "unique"){
        return(tapply(df[df$sample_id == x, 1], df[df$sample_id == x, 2], length))
    }
    if(unique_or_total == "total"){
        return(tapply(df[df$sample_id == x, 1], df[df$sample_id == x, 2], ff))
    }
}

config_file <- argv[1]
annotation_file <- argv[2]

out_dir="."
if(length(argv)==3){
	out_dir=argv[3]
}
config <- read.table(config_file, header = F, sep = "\t", stringsAsFactors = F,
                     quote = "")
df <- read.table(annotation_file, header = T, sep = "\t", stringsAsFactors = F,
                 comment.char = "@", quote = "", check.names = F)
df <- df[,c(1, ncol(df))]
df$sample_id <- sapply(df$ID, function(x) strsplit(x, split = "_")[[1]][1])
result_unique <- t(sapply(config[,4], f, "unique"))
result_total <- t(sapply(config[,4], f, "total"))
result_unique_tmp=result_unique


df_trans <- function(result_unique){
	data_trans=data.frame(a=0,b=0,c=0,d=0,e=0,f=0,g=0)
	colnames(data_trans)=c("known miRNA","novel miRNA","rRNA","snoRNA","snRNA","tRNA","unann")
	for(i in colnames(result_unique)){
		names=names(result_unique[,i])
		count=(result_unique[,i])[[1]]
		if(length(count[names(count)=="known miRNA"])==0){
			count[["known miRNA"]]=0		
		}
	        if(length(count[names(count)=="novel miRNA"])==0){
	                count[["novel miRNA"]]=0
	        }
	        if(length(count[names(count)=="rRNA"])==0){
	                count[["rRNA"]]=0
	        }
	        if(length(count[names(count)=="snoRNA"])==0){
	                count[["snoRNA"]]=0
	        }
	        if(length(count[names(count)=="snRNA"])==0){
	                count[["snRNA"]]=0
	        }
	        if(length(count[names(count)=="tRNA"])==0){
	                count[["tRNA"]]=0
	        }
	        if(length(count[names(count)=="unann"])==0){
	                count[["unann"]]=0
	        }
		data_trans[names,names(count)]=count[names(count)]
	}		
	data_trans=data_trans[-1,]
	return(data_trans)
}
if(dim(result_unique)[1]==1){

	result_unique=df_trans(result_unique)
	result_total=df_trans(result_total)
}
rownames(result_unique) <- config[,1]
rownames(result_total) <- config[,1]
result_unique <- cbind(Sample=rownames(result_unique), result_unique)
result_total <- cbind(Sample=rownames(result_total), result_total)
write.table(result_unique, paste(out_dir,"/all_annotation_summary_unique.txt",sep=""), sep = "\t", row.names = F,quote = F,)
write.table(result_total, paste(out_dir,"/all_annotation_summary_total.txt",sep=""), sep = "\t", row.names = F,quote = F,)
