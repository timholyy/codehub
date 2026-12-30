options(bitmapType='cairo')
library("optparse")
option_list <- list(
        make_option(c("-r", "--rds"), help="rds 对象"),
        make_option(c("-i", "--idents"), help=" the colnames in sce@meta.data "),
        make_option(c("-g", "--group"), help="the group select for analysis",default=NULL),
        make_option(c("-s", "--species"), help="物种类型"),
        make_option(c("-o", "--outdir"), help="result dir",default="./")
    
)
opt_parser=OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)
project_dir = './'
source('/PERSONALBIO/work/singlecell/s01/script/cellchat.func.R')
obj = readRDS(opt$rds)


    cell_inter_dir=opt$o
    if(!file.exists(cell_inter_dir)){
       dir.create(cell_inter_dir)
    }

    if(!(is.null(opt$g))){
        groups <-  unlist(strsplit(opt$group,split=",")) 
        obj <- subset(obj,cells=rownames(obj@meta.data[obj@meta.data$group %in% groups,]))
        print(unique(obj@meta.data$group))
    }
    run_cellchat(obj,idents=opt$i,species=opt$s)
