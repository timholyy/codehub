args<-commandArgs(TRUE);
file1<-args[1]
file2<-args[2]

library(ggplot2)
run01time<-read.table(file1,header=F)
run02time<-read.table(file2,header=F)
x<-as.vector(t(run01time))
y<-as.vector(t(run02time))
s<-cor.test(x,y)
r2<-s$estimate^2
#write.table(r2,file="run01vs02.correlatioin.txt",quote=F,row.names=F,col.names=F)
data<-data.frame(x=x,y=y)
g<-ggplot()+
   geom_point(data=data,aes(x = x,y = y),size = 0.4,color= "black") + 
   theme_bw() + 
   labs(title=paste("R2=",r2,sep="")) + 
   theme(plot.title = element_text(hjust = 0.5,size=10)) +
   xlab("run01 divtime") + 
   ylab("run02 divtime") 
   
ggsave(file="run01vs02.correlatioin.pdf",g,width= 5, height= 5)
ggsave(file="run01vs02.correlatioin.png",g,width= 5, height= 5)


