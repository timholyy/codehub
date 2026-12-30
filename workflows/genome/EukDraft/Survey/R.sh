xls=$1
a<-read.table("$xls")
b<-read.table("*.*merFreq")
pdf("$xls.pdf")
x<-1:255
plot(x,a$V1,type='l',col='red',ylab="Kmer Number",xlab="Kmer Frequence") 
lines(b$V1,col = "blue")
dev.off()
