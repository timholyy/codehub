#!/bin/bash
#SBATCH -J run_cellchat
#SBATCH -e cellchat.err
#SBATCH -o cellchat.out
#SBATCH --mem=80G
Rscript run_cellchat.R \
--rds for_cellchat.rds \
--idents celltype \
--species hsa \
--outdir ./