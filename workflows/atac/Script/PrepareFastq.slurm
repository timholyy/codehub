#!/bin/bash
#SBATCH   -p Batch6
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem=100M
#SBATCH   --job-name=PrepareFastq
#SBATCH   --output=PrepareFastq.%j.out
#SBATCH   --error=PrepareFastq.%j.err
#SBATCH   --parsable
sh merge.sh