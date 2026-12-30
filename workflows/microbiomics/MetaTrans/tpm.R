#!/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/envs/R3.6.1/bin/Rscript
suppressWarnings(library(tximport))
suppressWarnings(library(readr))
argv <- commandArgs(TRUE)

if (length(argv) != 2) {
    print("error")
}

name <- read.table('name',check.names= F)
sf <- paste0(argv[2], name$V2, '.quant.sf')
names(sf) <- name$V2
tx2gene <- read.table(argv[1])
colnames(tx2gene) <- c( 'TXNAME','GENEID')

txi.salmon <- tximport(sf, type='salmon', tx2gene=tx2gene, countsFromAbundance='scaledTPM')

write.table(txi.salmon, paste0(argv[2], '/genes_non-redundant_tpm.xls'), quote=F)
