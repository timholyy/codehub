library("ChIPseeker")

argv <- commandArgs(TRUE)
bedfile=argv[1]
out_dir=argv[2]

peak <- readPeakFile(bedfile)
pdf(paste(out_dir,"PeakDisOnChr.pdf",sep="/"))
covplot(peak, weightCol="V5")
dev.off()

png(paste(out_dir,"PeakDisOnChr.png",sep="/"))
covplot(peak, weightCol="V5")
dev.off()
