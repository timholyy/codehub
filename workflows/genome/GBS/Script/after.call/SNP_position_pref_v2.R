library(ggplot2)
Args <-  commandArgs(TRUE)
options(scipen=200)
# Args=c("SNP_Sequence_final_for_plot","2")

SNP_info <- read.table(Args[1],header=F,stringsAsFactors=F)

V1_2 <- rep(-5,length(SNP_info$V1))
V2_2 <- rep(-4,length(SNP_info$V1))
V3_2 <- rep(-3,length(SNP_info$V1))
V4_2 <- rep(-2,length(SNP_info$V1))
V5_2 <- rep(-1,length(SNP_info$V1))
V6_2 <- rep(0,length(SNP_info$V1))
V7_2 <- rep(1,length(SNP_info$V1))
V8_2 <- rep(2,length(SNP_info$V1))
V9_2 <- rep(3,length(SNP_info$V1))
V10_2 <- rep(4,length(SNP_info$V1))
V11_2 <- rep(5,length(SNP_info$V1))
final_num <- c(V1_2,V2_2,V3_2,V4_2,V5_2,V6_2,V7_2,V8_2,V9_2,V10_2,V11_2)
final_num <- factor(final_num)
final_str <- c(SNP_info$V1,SNP_info$V2,SNP_info$V3,SNP_info$V4,SNP_info$V5,SNP_info$V6,SNP_info$V7,SNP_info$V8,SNP_info$V9,SNP_info$V10,SNP_info$V11)
final_str <- factor(final_str)
final <- data.frame(final_str,final_num)
colnames(final) <- c("Base","Position")
final <- as.data.frame(final)
theme_set(theme_gray(base_size=11))

pic <- qplot(Position,data=final,geom="bar",fill=Base,width = 0.4)+
       scale_x_discrete(labels=c(-5:5))+
       scale_fill_brewer(palette = "Set2")+
       theme_bw()+
       theme(axis.text.x = element_text(angle=0),
        legend.title = element_blank(), 
        panel.border = element_blank(), 
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.text = element_text(size = 16, color = "black", face = "bold"),
        axis.title = element_text(size = 16, color = "black", face = "bold"),
        legend.text= element_text(size=16, color="black",  vjust=0.5, hjust=0.5),
        plot.title=element_text(size=16, color="black",hjust=0.5,face="bold"),
	#legend.title= element_text(size=15, color="black", face = "bold", vjust=0.5, hjust=0.5),
        strip.text = element_text(size = 16, color = "black", face = "bold")) +
  #theme(axis.line = element_line(size=1, colour = "black"))+ #坐标轴线
  labs(x = "\nThe Relative Position of Mutation Site", y = "Proportion\n")

       

ggsave(filename=paste(Args[2],'position_pref_SNP.png',sep="."),plot=pic,width=9,height=7)
ggsave(filename=paste(Args[2],'position_pref_SNP.pdf',sep="."),plot=pic,width=9,height=7)
