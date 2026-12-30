#!/bin/bash
#SBATCH   -p Batch2,Batch3,Batch5,Batch6,Batch7
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 12
#SBATCH --mem=40G
#SBATCH   --job-name=Count
#SBATCH   --output=Count.%j.out
#SBATCH   --error=Count.%j.err
#SBATCH   --parsable
#SBATCH   --dependency=afterok:1760604:+5
/PERSONALBIO/work/singlecell/s00/software/cellranger-atac-2.1.0/bin/cellranger-atac count --localcores 12 --id=B --fastqs=/PERSONALBIO/work/singlecell/s04/proj_doing/Test/0ATAC/1.raw_data --sample=B --reference=/PERSONALBIO/work/singlecell/s00/software/script/scATAC/scATAC_ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0