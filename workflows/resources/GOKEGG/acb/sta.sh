conda activate /PERSONALBIO/work/singlecell/s00/software/miniconda3/envs/kobas
https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/015/425/GCA_000015425.1_ASM1542v1/
bash build.genome.sh \
    Acinetobacter_baumannii_ATCC_17978.fasta  \
    GCA_000015425.1_ASM1542v1_genomic.gtf \
    acb \
    ./ \
    GCA_000015425.1_ASM1542v1_cds_from_genomic.fna



GCA_000015425.1_ASM1542v1_cds_from_genomic.fna