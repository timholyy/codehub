#!/bin/bash
#SBATCH -J C2L
#SBATCH -e C2L.err
#SBATCH -o C2L.out
#SBATCH -p Batch3
#SBATCH --mem=80G
python /PERSONALBIO/work/singlecell/s04/proj_doing/Test/cell2location/Spatial_cell2location.py \
--sc_input  /PERSONALBIO/work/singlecell/s04/proj_doing/Test/cell2location/matrix.loom \
--sc_format loom \
--celllabels /PERSONALBIO/work/singlecell/s04/proj_doing/Test/cell2location/metadata.csv \
--sp_input /PERSONALBIO/work/singlecell/s05/Analysis/YF20223814_23.12/SPA202312780/SpacerangerOut/A484/outs \
--sp_name A484 \
--batch  sample \
--outdir ./
