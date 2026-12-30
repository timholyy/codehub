#!/bin/bash
#SBATCH   -p Batch2,Batch3,Batch5,Batch6,Batch7
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=80G
#SBATCH   --job-name=Signac
#SBATCH   --output=Signac.%j.out
#SBATCH   --error=Signac.%j.err
#SBATCH   --parsable
#SBATCH   --dependency=afterok:1760608:+5
Rscript /PERSONALBIO/work/singlecell/s04/proj_doing/Test/scATAC/signac.R             --input_path summary --sample_info sample_info.txt             --species hsa --output_path summary --groupcompare compare_group.tsv