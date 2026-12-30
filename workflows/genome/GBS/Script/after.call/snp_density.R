#!/PERSONALBIO/Publicsoftware/R/R-3.4.4/bin/Rscript
library("CMplot")

args = commandArgs(T)
data = read.table(args[1], sep="\t", stringsAsFactors=F)

CMplot(data, 
       type="p", 
       plot.type="d", 
       bin.size=1e6, 
       chr.den.col=c("darkgreen", "yellow", "red"), 
       file="jpg", 
       memo="", 
       dpi=300, 
       file.output=TRUE, 
       verbose=FALSE, 
       width=9, 
       height=6)

CMplot(data, type="p", plot.type="d", bin.size=1e6, chr.den.col=c("darkgreen", "yellow", "red"), file="pdf", memo="", dpi=300, file.output=TRUE, verbose=FALSE, width=9, height=6)

# users can personally set the windowsize and the min/max of legend by:
# bin.size=1e6
# bin.range=c(min, max)
# memo: add a character to the output file name
# chr.labels: change the chromosome names
