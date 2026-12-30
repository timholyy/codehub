library("methylKit")
arguments=commandArgs(TRUE)
infile=arguments[1]
outdir=arguments[2]

df=read.table(infile,header=F,sep="\t",quote='')
compare_name=sub(".infile","",infile)


file.list=as.list(as.vector(df[,3]))
group=unique(df[,2])

treat=c()
for(m in 1:(length(group))){
	xx=df[df[,2]==group[m],2]
	treat=c(treat,rep(m-1,length(xx)))
}

#context: methylation context string, ex: CpG,CHG,CHH, etc
myobj=methRead(file.list,sample.id=as.list(as.vector(df[,1])),assembly="hg38",treatment=treat,context = "CpG")
meth=unite(myobj, destrand=FALSE)

myDiff = calculateDiffMeth(meth)
#type = "hyper"/"hypo"/"all"
myDiff25p = getMethylDiff(myDiff,difference = 25,qvalue = 1,type ="all")
save.image(file=paste(outdir,paste0(compare_name,".RData"),sep="/"))
write.table(myDiff25p,paste(outdir,paste0(compare_name,".result.txt"),sep="/"),sep="\t",quote=F,)

