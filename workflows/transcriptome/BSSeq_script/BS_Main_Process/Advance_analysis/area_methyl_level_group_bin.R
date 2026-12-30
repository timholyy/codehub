suppressMessages(library("optparse"))
option_list <- list(
  make_option(c("-i","--input_file"),type="character",help="result.txt"),
  make_option(c("-o","--outdir"),type="character",default="./",help="outdir")
)
opt <- parse_args(OptionParser(option_list=option_list))
if(is.null(opt$input_file)){
  print_help(OptionParser(option_list=option_list));
  stop("must give -i/input_file ", call.=FALSE)
 }

out_dir= opt$outdir


library("ggplot2")
library("ggthemes")
library("tidyr")

#df最后一列里面添加了分组信息

df<-read.delim(opt$input_file)
df<-aggregate(df$methylation,list(df$group,df$position,df$mC_type,df$bin,df$win),mean)
colnames(df)<-c("group","position","mC_type","bin","win","methylation")
#sample <- unique(df$sample)
mC_type<-unique(df$mC_type)

#for (x in sample){
#  data <- df[df$sample == x ,]
#  ggplot(data,aes(x = bin,y = methylation*100,colour = mC_type,group = mC_type)) +geom_line(size = 1) +scale_color_hue(direction = 1) +geom_point(size=1.2)+scale_x_continuous(breaks=c(10,30,50,70,90,110),labels=c("UP 2000","DNA","LINE","SINE","LTR","DOWN 2000"))+theme_base()+theme(axis.ticks.x   = element_blank())+geom_vline(xintercept = 20,linetype="dotted")+geom_vline(xintercept = 20,linetype="dotted")+geom_vline(xintercept = 40,linetype="dotted")+geom_vline(xintercept = 60,linetype="dotted")+geom_vline(xintercept = 80,linetype="dotted")+geom_vline(xintercept = 100,linetype="dotted")+labs(y="Methylation level (%)",x="",colour=NULL)
#  ggsave(paste(out_dir,"/",x,".region_methylation_bin.pdf",sep=""),height=8,width=12)
#  ggsave(paste(out_dir,"/",x,".region_methylation_bin.png",sep=""),height=8,width=12)
#}

for (x in mC_type){
  data <- df[df$mC_type == x ,]
  ggplot(data,aes(x = bin,y = methylation*100,colour = group,group = group)) +geom_line(size = 1) +scale_color_hue(direction = 1) +geom_point(size=1.2)+scale_x_continuous(breaks=c(10,30,50,70,90,110),labels=c("UP 2000","DNA","LINE","SINE","LTR","DOWN 2000"))+theme_base()+theme(axis.ticks.x   = element_blank())+geom_vline(xintercept = 20,linetype="dotted")+geom_vline(xintercept = 20,linetype="dotted")+geom_vline(xintercept = 40,linetype="dotted")+geom_vline(xintercept = 60,linetype="dotted")+geom_vline(xintercept = 80,linetype="dotted")+geom_vline(xintercept = 100,linetype="dotted")+labs(y="Methylation level (%)",x="",colour=NULL)
  ggsave(paste(out_dir,"/",x,".region_methylation_group_bin.pdf",sep=""),height=8,width=12)
  ggsave(paste(out_dir,"/",x,".region_methylation_group_bin.png",sep=""),height=8,width=12)
}


