#!/bin/bash
#SBATCH -J ATAC
#SBATCH -e ATAC.err
#SBATCH -o ATAC.out

python /PERSONALBIO/work/singlecell/s04/proj_doing/Test/ATAC/run_atac2.py \
    --sample_info sample_info.txt \
    --sample sample.txt \
    --datamanage /PERSONALBIO/work/singlecell/s04/proj_doing/Test/ATAC/00_raw_data \
    --species hsa \
    --batch Batch6 \
    --contract PN20230703026 \
    --partner XXX \
    --workdir ./ \
    --step 2 \
    --groupcompare compare_group.tsv
###### conda activate /PERSONALBIO/work/singlecell/s05/software/Signac