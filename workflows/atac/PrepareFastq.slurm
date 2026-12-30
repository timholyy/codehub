#!/bin/bash
#SBATCH   -p Batch2,Batch3,Batch5,Batch6,Batch7
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem=100M
#SBATCH   --job-name=PrepareFastq
#SBATCH   --output=PrepareFastq.%j.out
#SBATCH   --error=PrepareFastq.%j.err
#SBATCH   --parsable
sh merge.sh