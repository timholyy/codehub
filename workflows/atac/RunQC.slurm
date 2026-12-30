#!/bin/bash
#SBATCH   -p Batch2,Batch3,Batch5,Batch6,Batch7
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 6
#SBATCH --mem=6G
#SBATCH   --job-name=RunQC
#SBATCH   --output=RunQC.%j.out
#SBATCH   --error=RunQC.%j.err
#SBATCH   --parsable
#SBATCH   --dependency=afterok:1760604:+5
/PERSONALBIO/work/singlecell/s00/software/FastQC/fastqc -t 6 -o /PERSONALBIO/work/singlecell/s04/proj_doing/Test/0ATAC/QC /PERSONALBIO/work/singlecell/s04/proj_doing/Test/0ATAC/1.raw_data/*/*gz