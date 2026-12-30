#!/bin/bash
#SBATCH -J Recluster
#SBATCH -e Recluster.err
#SBATCH -o Recluster.out
#SBATCH -p Batch2,Batch3,Batch5,Batch6,Batch7
#SBATCH --mem=80G

bash build.genome.sh \
    Acinetobacter_baumannii_aye_gca_000069245.ASM6924v1.dna_sm.toplevel.fa \
    Acinetobacter_baumannii_aye_gca_000069245.ASM6924v1.58.gtf \
    acb \
    ./ \
    cds.fna

