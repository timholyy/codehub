#!/bin/bash
#SBATCH   -p Batch3
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 6
#SBATCH --mem=6G
#SBATCH   --job-name=runQC
#SBATCH   --output=runQC.%j.out
#SBATCH   --error=runQC.%j.err
#SBATCH   --parsable
#SBATCH   --dependency=afterok:1407136:+5
/PERSONALBIO/work/singlecell/s00/software/FastQC/fastqc -j /PERSONALBIO/work/singlecell/s00/software/miniconda3/envs/stdpipe/bin/java -t 6 -o QC /PERSONALBIO/work/singlecell/s04/proj_doing/Test/Cat/1.raw_data/*/*gz