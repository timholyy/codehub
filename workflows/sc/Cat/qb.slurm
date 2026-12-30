#!/bin/bash
#SBATCH -J std
#SBATCH -e std.err
#SBATCH -o std.out
python /PERSONALBIO/work/singlecell/s04/proj_doing/Test/Cat/run_sc.V3.py  \
--sample_info sample_info.txt \
--datamanage /PERSONALBIO/work/datamanage/Datum/singlecell/2023 \
--species hsa \
--batch Batch6 \
--mt ^MT \
--mt_cut 20 \
--contract PN20230620052 \
--workdir ./ \
--partner xxx \
--step 1
