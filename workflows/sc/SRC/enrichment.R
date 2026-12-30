options(bitmapType='cairo')
library("optparse")
option_list <- list(
        make_option(c("-g", "--genes"), help=" import all_markers.xls " ),
        make_option(c("-t", "--type"), help="type of species, at now include hsa,mmu and hsa",default='mmu'),
        make_option(c("-o", "--output"), help=" output")
)

opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/enrichment2.r")
source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/color/color.R")
colors = colorls$"NPG"
library(Seurat)
print("read gene.xls")
markers <- read.table(opt$genes,header = T)
genelist = markers$X
out_dir=opt$output
if(!dir.exists(out_dir)){
  dir.create(out_dir)
}
enrichment(species=opt$type,outDir=out_dir,geneList=genelist)
