#!/bin/bash
#SBATCH   -p Batch6
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 12
#SBATCH --mem=40G
#SBATCH   --job-name=ATAC_Count
#SBATCH   --output=ATAC_Count.%j.out
#SBATCH   --error=ATAC_Count.%j.err
#SBATCH   --parsable
#SBATCH   --dependency=afterok:1:+5
/PERSONALBIO/work/singlecell/s00/software/cellranger-atac-2.1.0/bin/cellranger-atac count                 --localcores 12 --id=A2 --fastqs=/PERSONALBIO/work/singlecell/s04/proj_doing/Test/ATAC/1.raw_data --sample=A2 --reference=/PERSONALBIO/work/singlecell/s00/software/script/scATAC/scATAC_ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0