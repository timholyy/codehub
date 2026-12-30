#!/bin/bash
#SBATCH   -p Batch3
#SBATCH   --job-name=cytotrace
#SBATCH   --output=cytotrace.out
#SBATCH   --error=cytotrace.err
#SBATCH   --parsable
Rscript /PERSONALBIO/work/singlecell/s05/czscript/scRNA/CytoTRACE/script/Cytotrace.R \
--rds "/PERSONALBIO/work/singlecell/s05/czscript/scRNA/GeneSetScore/AddModuleScore_UCell/test.rds" \
--subsamplesize "1000" \
--matrixtype "data" \
--prefix test1 \
--ident seurat_clusters \
--outdir /PERSONALBIO/work/singlecell/s05/czscript/scRNA/CytoTRACE/test/test1/test2

