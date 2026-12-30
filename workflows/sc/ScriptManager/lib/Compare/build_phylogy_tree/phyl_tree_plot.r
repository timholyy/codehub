library(ape)
argv <- commandArgs(TRUE)
in_file=argv[1]
out_dir=argv[2]
tr <-read.tree(in_file)

png(paste(out_dir,"tree.png",sep="/"))
plot(tr)
#add.scale.bar(x=0.1,y=0.1)
axis(1)
dev.off()

pdf(paste(out_dir,"tree.pdf",sep="/"))
plot(tr)
#add.scale.bar(x=0.1,y=0.1)
axis(1)
dev.off()
