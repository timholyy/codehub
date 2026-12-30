
mamba deactivate
mamba remove -n smk --all
mamba env create -f smk.yml
/usr/bin/bash
mamba activate smk
mamba clean -i -y
mamba env create -f /home/data/wd/victor/chip/workflow/star.yml
mamba activate star
snakemake --version
snakemake --unlock
bash
~/mambaforge/envs/smk/bin/
snakemake -c 16 --use-conda --rerun-incomplete 
STAR --version
STAR -V