#!/bin/bash
#SBATCH   -p Batch6
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=80G
#SBATCH   --job-name=Signac
#SBATCH   --output=Signac.%j.out
#SBATCH   --error=Signac.%j.err
#SBATCH   --parsable
#SBATCH   --dependency=afterok:1587995:+5
Rscript             /PERSONALBIO/work/singlecell/s04/proj_doing/Test/ATAC/signac.R             --input_path summary --sample_info sample_info.txt             --species hsa --output_path summary --groupcompare compare_group.tsv