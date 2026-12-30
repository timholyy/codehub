library(ggplot2)
arguments=commandArgs(TRUE)
directory=arguments[1]
setwd(directory)

df1 <- read.table("CG.coverage_depth",header=F)
df1[,3] <- "CG"
df2 <- read.table("CHG.coverage_depth",header=F)
df2[,3] <- "CHG"
df3 <- read.table("CHH.coverage_depth",header=F)
df3[,3] <- "CHH"

df <- rbind(df1,df2,df3)
df <- df[df[,1]<101,]
colnames(df)=c("depth","count","context")

ggplot(data=df,aes(x=depth,y=count,color=context))+geom_line()+labs(x="Depth of Cytosine",y="Number of Methylate Cytosine")+theme_light()+scale_y_log10()
ggsave("Methylated_Cytosine_Coverage.pdf")



df1 <- read.table("CG.Cytosine_depth",header=F)
df1[,4] <- "CG"
df2 <- read.table("CHG.Cytosine_depth",header=F)
df2[,4] <- "CHG"
df3 <- read.table("CHH.Cytosine_depth",header=F)
df3[,4] <- "CHH"
df <- rbind(df1,df2,df3)
df <- df[df[,1]<101,]
colnames(df)=c("depth","count","cumulate","context")

ggplot(data=df,aes(x=depth,y=count,color=context))+geom_line()+labs(x="Depth of Cytosine",y="Number of Cytosine")+theme_light()+scale_y_log10()
ggsave("Cytosine_Coverage.pdf")

ggplot(data=df,aes(x=depth,y=cumulate,color=context))+geom_line()+labs(x="Depth of Cytosine",y="Cumulate of Cytosine")+theme_light()+scale_y_log10()
ggsave("Cytosine_cumulate_Coverage.pdf")
