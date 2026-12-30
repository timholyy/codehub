#!/bin/bash
#SBATCH   -p Batch2,Batch3,Batch5,Batch6,Batch7
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=80G
#SBATCH   --job-name=VDJ
#SBATCH   --output=VDJ.out
#SBATCH   --error=VDJ.err
#SBATCH   --parsable
Rscript VDJ.R -i \
/PERSONALBIO/work/singlecell/s04/proj_doing/202401/PN20231126006/SPA2024011932