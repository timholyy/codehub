#! /usr/bin/env Rscript

arguments=commandArgs(TRUE)
in_file=arguments[1]
out_file=arguments[2]
convertion=arguments[3]

f<-function(data){
  x=dbinom(as.numeric(data[4]),as.numeric(data[5]),1-as.numeric(convertion))
}
df=read.table(in_file,header=F,sep="\t")
df[,ncol(df)+1]=apply(df,1,f)
write.table(df,out_file,sep="\t",quote=F,append=T,row.names =F,col.names =F)



