#!/YZGROUP/personalbio/transcriptome/software/R-3.4.2-1/bin/Rscript
library(optparse)

option_list <- list(
  make_option(c("-A", "--expressionFile1"), help="expression file"),
  make_option(c("-B", "--expressionFile2"), help="expression file %default", default="."),
  make_option(c("-p", "--pvalue"), help="pvalue, default %default",default="0.05"),
  make_option(c("-r", "--correlation"), help="correlation, default %default",default="0.95"),
  make_option(c("-O", "--out"), help="out prefix, default %default",default="out")
)

opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

if(is.null(opt$expressionFile1)){
  print_help(opt_parser);
  stop("must give -E1/--expressionFile1", call.=FALSE)
}

expressionFile1=opt$expressionFile1
expressionFile2=opt$expressionFile2
pvalue=opt$pvalue
correlation=opt$correlation
out=opt$out
if(expressionFile2 == "."){expressionFile2=expressionFile1}

cat("     [expressionFile1]: ",expressionFile1,"\n")
cat("     [expressionFile2]: ",expressionFile2,"\n")
cat("     [pvalue]: ",pvalue,"\n")
cat("     [correlation]: ",correlation,"\n")
cat("     [out]: ",out,"\n\n\n")

READRPKM<-function(file){
	expressionFile1=file
	data=read.table(expressionFile1,head=T,row.names=1)
	name=read.table(expressionFile1,nrow=1,head=F,row.names=1)
	colnames(data)=t(name[1,])

	# get the Top5000 genes of largest mad
	dim(data)
	cat("\n  [file]: ",expressionFile1,"\n")
	cat("\n    Rawdata: ",dim(data),"\n")
	mad=apply(data,1,mad)
	# size=round((dim(data)[1])/3)
	# cat(names(mad),"\n")
	data_filter2=data[names(mad[order(mad, decreasing = T)[1:min(3000,length(mad))]]),]
	dim(data_filter2)
	cat("    get high mad genes: ",dim(data_filter2),"\n")
	# get the genes of max RPKM >1
	max=apply(data_filter2,1,max)
	data_filter=data_filter2[max>1,]
	cat("    get expressed genes( max FPKM>1): ",dim(data_filter),"\n\n")
	#print(head(data_filter,n=2))
	return(data_filter)
}


COR_DF_DF<-function(df1,df2,pvalue,correlation){
	# df1=data1
	# df2=data2
	# vector=t(vector)
	# result=data.frame()
	result=list()
	for(i in rownames(df1)) {
		cat("        [",i,"]   ",date(),"\n")
		name1=colnames(df1[i,])
		# cat(rownames(df2),"\n")
		for(j in rownames(df2)) {
			v1=t(df1[i,name1])
			v2=t(df2[j,name1])
			# cat(!is.na(v1),"\n")
			#cat(!is.na(v2),"\n")
			if(length(!is.na(v1))!=length(!is.na(v2))){
				cat("-A and -B need to be given expression for same samples \n\n")
				q()
				n
			}
			# print(v1)
			# print(v2)
			n1=colnames(v1)
			n2=colnames(v2)
			cor=cor.test(v1,v2)
			name=paste(n1,n2,sep="\t")
			p_this=cor[[3]]
			cor_this=cor[[4]]
			value=paste(p_this,cor_this,sep="\t")
			#df_tmp=data.frame(Gene1=n1,Gene2=n2,Pvalue=cor[[3]],Correlation=cor[[4]])
			#result=rbind(result,df_tmp)
			if((p_this<pvalue)&&(abs(cor_this)>correlation)){
				result[[name]]=value
			}
		}
	}
	return(result)
}


# expressionFile1="lncRNA.fpkm"
# expressionFile2="mRNA.fpkm"
# pvalue=0.05
# correlation=0.95

data1=READRPKM(expressionFile1);
data2=READRPKM(expressionFile2);

cor_list=COR_DF_DF(data1,data2,pvalue,correlation)
cor_df=data.frame(names(unlist(cor_list)),unlist(cor_list))

if(dim(cor_df)[1]==0){
	cat("\n------------------------------------------\n[WARNING] no correlation results\n\n")
	 writeLines(c(paste("Gene1","Gene2",sep="\t"),paste("Pvaue","corelation",sep="\t")), con=out, sep="\t")
}else{
	colnames(cor_df)=c(paste("Gene1","Gene2",sep="\t"),paste("Pvaue","corelation",sep="\t"))
	write.table(cor_df,out,sep="\t",quote=F,row.names=F)
}
