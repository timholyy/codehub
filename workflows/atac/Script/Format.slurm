#!/bin/bash
#SBATCH   -p Batch6
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=50M
#SBATCH   --job-name=Format
#SBATCH   --output=Format.%j.out
#SBATCH   --error=Format.%j.err
#SBATCH   --parsable
#SBATCH   --dependency=afterok:1:2:3:4:1587995:1587996:+5
ln -s summary Test/ATAC;