#!/bin/bash
#SBATCH   -p Batch6
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 6
#SBATCH --mem=6G
#SBATCH   --job-name=runQC
#SBATCH   --output=runQC.%j.out
#SBATCH   --error=runQC.%j.err
#SBATCH   --parsable
#SBATCH   --dependency=afterok:1512100:+5
/PERSONALBIO/work/singlecell/s00/software/FastQC/fastqc -t 6 -o QC /PERSONALBIO/work/singlecell/s04/proj_doing/Test/ATAC/1.raw_data/*/*gz