library(ggplot2)



file_in=commandArgs(T)[1]
sample=commandArgs(T)[2]
options(scipen=200)


#file_in="SNP_frequency_total"

dt=read.table(file_in,head=T)

#sum of TvTs count
sum_type = tapply(dt$Count,dt$Type1,sum)
df_sum_type = data.frame(t(sum_type))
Ts_p<-df_sum_type$Ts/(df_sum_type$Ts+df_sum_type$Tv)
Tv_p<-df_sum_type$Tv/(df_sum_type$Ts+df_sum_type$Tv)
Ts_label<-paste0("Ts (",format(Ts_p*100,digits = 4),"%)")
Tv_label<-paste0("Tv (",format(Tv_p*100,digits = 4),"%)")
Type1_label<-c(Ts_label,Tv_label)
dt$Type1_label<-factor(dt$Type1,levels=c("Ts","Tv"),labels=Type1_label)
#reorder legend
dt$Type<-factor(dt$Type,levels=rev(levels(dt$Type)))


p=ggplot(dt, aes(x = Stat, y = Count, fill = Type))+
  scale_y_continuous(expand=expand_scale(mult=c(0,0.05),add=c(0,0)))+
  geom_bar(stat="identity",width=0.5,position = position_stack(reverse = TRUE))+
  coord_flip()+ylab("\nMutation Counts")+xlab("")+
  #scale_fill_brewer(palette = "Set2")
  #scale_fill_manual(values = c("#AAABD3","#fbd14b","#ff7473"))
  scale_fill_manual(values = c("#0072BB","#F06D06","#2B2B2B"))

if(length(dt$Type1)>0){
  p=p + facet_grid(Type1_label~.,scales="free",space ="free")
}

p=p+theme(
  #panel.background=element_blank(),
  plot.margin = margin(1, 0.5, 0.5, 0.5, "cm"),
  panel.background=element_rect(fill=NA,color="gray50"),
  panel.border = element_rect(fill=NA,size=0.5),
  axis.ticks=element_line(color = "gray20"),
  panel.grid=element_blank(),
  axis.line.y=element_line(colour="gray20"),
  axis.line.x=element_line(colour="gray20"),
  axis.title.x=element_text(size=14,face="bold",colour="gray20"),
  axis.title.y=element_text(size=14,face="bold",colour="gray20"),
  axis.text=element_text(size=13,face="bold",colour="gray20"),
  axis.ticks.x=element_line(size=1),
  axis.ticks.y=element_line(size=1),
  #legend.position = c(0.8,0.5),
  legend.key=element_blank(),
  legend.text=element_text(size=13,colour="gray20"),
  legend.title=element_blank(),
  strip.background = element_rect(size=1,colour = "#e1eef6",fill="#e1eef6"),  ##f0f5f9
  strip.text = element_text(face="bold",size=15),
  #strip.placement="inside",
  plot.title = element_text(size=15,face="bold",hjust = 0.5))


pdf=paste("SNP_frequency_",sample,".pdf",sep="")
png=paste("SNP_frequency_",sample,".png",sep="")
ggsave(png,p,dpi = 300,width=8,height=6)
ggsave(pdf,p,dpi = 300,width=8,height=6)
