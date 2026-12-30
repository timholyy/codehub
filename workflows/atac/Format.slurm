#!/bin/bash
#SBATCH   -p Batch2,Batch3,Batch5,Batch6,Batch7
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=100M
#SBATCH   --job-name=Format
#SBATCH   --output=Format.%j.out
#SBATCH   --error=Format.%j.err
#SBATCH   --parsable
#SBATCH   --dependency=afterok:1760604:1760605:1760606:1760607:1760608:1760609:+5
ln -s /PERSONALBIO/work/singlecell/s04/proj_doing/Test/0ATAC/summary /PERSONALBIO/work/singlecell/s04/proj_doing/Test/0ATAC/Test/0ATAC;