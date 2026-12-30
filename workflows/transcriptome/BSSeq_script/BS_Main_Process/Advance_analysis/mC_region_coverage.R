suppressMessages(library("optparse"))
option_list <- list(
  make_option(c("-c","--coverage"),type="character",help="coverage"),
  make_option(c("-o","--outdir"),type="character",default="./",help="outdir")
)
opt <- parse_args(OptionParser(option_list=option_list))
if(is.null(opt$coverage)){
  print_help(OptionParser(option_list=option_list));
  stop("must give -c/coverage ", call.=FALSE)
 }
out_dir= opt$outdir


library("ggplot2")
library("tidyr")

df<-read.delim(opt$coverage)
colnames(df)<-c("Sample","area","C","CG","CHH","CHG")
df<-df %>% gather(mC_type,methylation_coverage,C:CHG)
sample <- unique(df$Sample)

for (x in sample){
  data <- df[df$Sample == x ,]
  ggplot(data=data,aes(area,weight=methylation_coverage))+geom_bar(aes(fill=mC_type),position = "dodge",width=0.7)+labs(y="Methylate CX %",x="region",fill=NULL)
  ggsave(paste(out_dir,"/",x,".region_methylation_coverage.pdf",sep=""),height=8,width=12)
  ggsave(paste(out_dir,"/",x,".region_methylation_coverage.png",sep=""),height=8,width=12)
}


