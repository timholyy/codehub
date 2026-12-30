#!/bin/bash
#SBATCH -J scATAC
#SBATCH -e scATAC.err
#SBATCH -o scATAC.out
python /PERSONALBIO/work/singlecell/s04/proj_doing/Test/0ATAC/scATAC/run_atac.py \
    --sample_info sample_info.txt \
    --sample sample.txt \
    --datamanage /PERSONALBIO/work/singlecell/s04/proj_doing/Test/0ATAC/PN20230703026 \
    --species hsa \
    --batch Batch2,Batch3,Batch5,Batch6,Batch7 \
    --contract PN20230703026 \
    --partner XXX \
    --workdir ./ \
    --step 1,2,3,4 \
    --groupcompare compare_group.tsv
