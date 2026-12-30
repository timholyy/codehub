#!/bin/bash
#SBATCH   -p Batch6
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 6
#SBATCH --mem=40G
#SBATCH   --job-name=Aggr
#SBATCH   --output=Aggr.%j.out
#SBATCH   --error=Aggr.%j.err
#SBATCH   --parsable
#SBATCH   --dependency=afterok:3:+5
/PERSONALBIO/work/singlecell/s00/software/cellranger-atac-2.1.0/bin/cellranger-atac             aggr --id=Aggr --csv=Aggr.csv --reference=/PERSONALBIO/work/singlecell/s00/software/script/scATAC/scATAC_ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0