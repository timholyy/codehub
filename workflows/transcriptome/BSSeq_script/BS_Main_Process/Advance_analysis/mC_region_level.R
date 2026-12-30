suppressMessages(library("optparse"))
option_list <- list(
  make_option(c("-c","--level"),type="character",help="level"),
  make_option(c("-o","--outdir"),type="character",default="./",help="outdir")
)
opt <- parse_args(OptionParser(option_list=option_list))
if(is.null(opt$level)){
  print_help(OptionParser(option_list=option_list));
  stop("must give -c/level ", call.=FALSE)
 }
out_dir= opt$outdir


library("ggplot2")
library("tidyr")

df<-read.delim(opt$level)
colnames(df)<-c("Sample","area","CG","CHG","CHH","C")
df<-df %>% gather(mC_type,methylation_level,CG:C)
sample <- unique(df$Sample)

for (x in sample){
  data <- df[df$Sample == x ,]
  ggplot(data=data,aes(area,weight=methylation_level))+geom_bar(aes(fill=mC_type),position = "dodge")+labs(y="Methylate CX %",x="region",fill=NULL)
  ggsave(paste(out_dir,"/",x,".region_methylation_level.pdf",sep=""))
  ggsave(paste(out_dir,"/",x,".region_methylation_level.png",sep=""))
}


