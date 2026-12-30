
scatterplot3d(rep(1:6,each=7),rep(1:7,6),y,box=F, x.ticklabs=rownames(df),type="h",color=rep(rainbow(7),6),angle=20,pch="",lwd=8,xlab="SSR motif unit",zlab="Repeat count",main="Distribution of SSR Motifs",ylab="repeat_type")
legend("topright",legend=c("5-8","9-12","13-16","17-20","21-24","25-28","29-33"),col=rainbow(7),pch=20)
