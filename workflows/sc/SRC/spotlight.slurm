#!/bin/bash
#SBATCH -J SPOTlight
#SBATCH -e SPOTlight.err
#SBATCH -o SPOTlight.out
#SBATCH   --mem=120G
#SBATCH -p Batch3
#SBATCH   --time=1-00:00:00
Rscript /PERSONALBIO/work/singlecell/s05/czscript/ST/ST_spotlight/spotcz.R \
--scrds	"/PERSONALBIO/work/singlecell/s05/Analysis/YF20223814/SPA2023082460_multianno/addanno/rename_seuratobj.rds" \
--strds	"/PERSONALBIO/work/singlecell/s05/Analysis/YF20223814_23.12/SPA2023124430_deconvolution/spotlight/A484_v3ST.rds" \
--outdir ./A484