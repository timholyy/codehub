#source /Business/psn_company/Publicsoftware/PKG/miniconda3/bin/activate metawrap-env # nanjing
#source /PERSONALBIO/Publicsoftware/miniconda2/bin/activate ~/../Mb02/.conda/envs/metawrap #shanghai
#source ~m00/project/MetaDenovo_V1/envs/miniconda3/bin/activate /PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/envs/metawrap-env  #yaogu HPC
#source ~/../m00/software/biosoftware/miniconda3/bin/activate metawrap-env
source ~/../m13/miniconda3/bin/activate metawrap-env
PERL5LIB=''
#mkdir -p ~/.checkm/hmms/
set -euxo pipefail
SAMPLE=$1
####metawrap binning####
mkdir -p 1_INITIAL_BINNING
#mkfifo 2_cleandata/${SAMPLE}_clean_1.fastq
#exec 6<>2_cleandata/${SAMPLE}_clean_1.fastq
#mkfifo 2_cleandata/${SAMPLE}_clean_2.fastq
#exec 6<>2_cleandata/${SAMPLE}_clean_2.fastq
zcat  2_cleandata/${SAMPLE}_clean_R1.fq.gz > 2_cleandata/${SAMPLE}_clean_1.fastq
#pid1=$!
zcat  2_cleandata/${SAMPLE}_clean_R2.fq.gz > 2_cleandata/${SAMPLE}_clean_2.fastq
#pid2=$!
metawrap binning -o 1_INITIAL_BINNING/${SAMPLE} -t 8 -a 3_assembly/${SAMPLE}_contig.fa \
  --maxbin2 --metabat2 --concoct  2_cleandata/${SAMPLE}_clean_1.fastq 2_cleandata/${SAMPLE}_clean_2.fastq --run-checkm
test -s 1_INITIAL_BINNING/${SAMPLE}/work_files/concoct_out/clustering_gt1000_merged.csv || \
    (echo "Sample: "${SAMPLE}" failed at 1_INITIAL_BINNING/ " > ${SAMPLE}_binning.failed;  exit 0)

####metawrap bin_refinement####
mkdir -p 2_BIN_REFINEMENT
rm -r 1_INITIAL_BINNING/${SAMPLE}/work_files
#pigz -p 8 INITIAL_BINNING/${SAMPLE}/*_bins/*fa
metawrap bin_refinement -o 2_BIN_REFINEMENT/${SAMPLE} -t 8 -A 1_INITIAL_BINNING/${SAMPLE}/metabat2_bins/ \
  -B 1_INITIAL_BINNING/${SAMPLE}/maxbin2_bins/ -C 1_INITIAL_BINNING/${SAMPLE}/concoct_bins/ -c 50 -x 10
test -s 2_BIN_REFINEMENT/${SAMPLE}/work_files/binsO.stats || \
    (echo "Sample: "$SAMPLE" failed at 2_BIN_REFINEMENT/"> ${SAMPLE}_binning.failed ;exit 0)

####metawrap reassemble_bins####
mkdir -p 3_BIN_REASSEMBLY
rm -r 2_BIN_REFINEMENT/${SAMPLE}/work_files
pigz -p 8 1_INITIAL_BINNING/${SAMPLE}/*_bins/*fa
pigz -p 8 2_BIN_REFINEMENT/${SAMPLE}/concoct_bins/*fa
pigz -p 8 2_BIN_REFINEMENT/${SAMPLE}/maxbin2_bins/*fa
pigz -p 8 2_BIN_REFINEMENT/${SAMPLE}/metabat2_bins/*fa
metawrap reassemble_bins -o 3_BIN_REASSEMBLY/${SAMPLE} \
  -1 2_cleandata/${SAMPLE}_clean_1.fastq -2 2_cleandata/${SAMPLE}_clean_2.fastq \
  -t 8 -m 50 -c 50 -x 10 -b 2_BIN_REFINEMENT/${SAMPLE}/metawrap_50_10_bins
test -s 3_BIN_REASSEMBLY/${SAMPLE}/work_files/reassembled_bins.stats || \
    (echo "Sample: "$SAMPLE" failed at 3_BIN_REASSEMBLY/"> ${SAMPLE}_binning.failed ;exit 0)

####metawrap blobology####
rm -r 3_BIN_REASSEMBLY/${SAMPLE}/work_files/
cat 3_BIN_REASSEMBLY/${SAMPLE}/reassembled_bins/*fa > 3_assembly/${SAMPLE}_rb_bins.fa
mkdir -p 4_BLOBOLOGY
metawrap blobology -a 3_assembly/${SAMPLE}_rb_bins.fa -t 8 -o 4_BLOBOLOGY/${SAMPLE} --bins 3_BIN_REASSEMBLY/${SAMPLE}/reassembled_bins/ \
  2_cleandata/${SAMPLE}_clean_1.fastq 2_cleandata/${SAMPLE}_clean_2.fastq &

####metawrap classify_bins####
mkdir -p 5_BIN_CLASSIFICATION
metawrap classify_bins -b 3_BIN_REASSEMBLY/${SAMPLE}/reassembled_bins -o 5_BIN_CLASSIFICATION/${SAMPLE} -t 8 &

####metawrap quant_bins####
mkdir -p 6_BIN_QUANT_BINS
metawrap quant_bins -b 3_BIN_REASSEMBLY/${SAMPLE}/reassembled_bins/ -o 6_BIN_QUANT_BINS/${SAMPLE} -t 8 \
  -a 3_assembly/${SAMPLE}_rb_bins.fa 2_cleandata/${SAMPLE}_clean_1.fastq 2_cleandata/${SAMPLE}_clean_2.fastq &

####metawrap annotate_bins####
mkdir -p 7_BIN_FUNCT_ANNOT
metaWRAP annotate_bins -o 7_BIN_FUNCT_ANNOT/${SAMPLE} -t 8 -b 3_BIN_REASSEMBLY/${SAMPLE}/reassembled_bins/ &

wait
####completeness check#####
test -s 4_BLOBOLOGY/${SAMPLE}/blobplot_figures_only_binned_contigs/${SAMPLE}_contig.binned.blobplot.bin.png || \
    (echo "Sample: "$SAMPLE" failed at 4_BLOBOLOGY/">> ${SAMPLE}_binning.failed)
test -s 4_BLOBOLOGY/${SAMPLE}/blobplot_figures_only_binned_contigs/${SAMPLE}_contig.binned.blobplot.bin.png && \
    (rm 4_BLOBOLOGY/${SAMPLE}/${SAMPLE}_contig.fa*)

test -s 5_BIN_CLASSIFICATION/${SAMPLE}/bin_taxonomy.tab|| \
    (echo "Sample: "$SAMPLE" failed at 5_BIN_CLASSIFICATION/">> ${SAMPLE}_binning.failed)
test -s 5_BIN_CLASSIFICATION/${SAMPLE}/bin_taxonomy.tab && \
    (rm 5_BIN_CLASSIFICATION/${SAMPLE}/all_contigs.fa 5_BIN_CLASSIFICATION/${SAMPLE}/binning.log 5_BIN_CLASSIFICATION/${SAMPLE}/binning.log)

test -s 6_BIN_QUANT_BINS/${SAMPLE}/bin_abundance_table.tab || \
    (echo "Sample: "$SAMPLE" failed at 6_BIN_QUANT_BINS/">> ${SAMPLE}_binning.failed)
test -s 6_BIN_QUANT_BINS/${SAMPLE}/bin_abundance_table.tab && \
    (rm 6_BIN_QUANT_BINS/${SAMPLE}/assembly_index/*bins )

test -s `find 7_BIN_FUNCT_ANNOT/${SAMPLE}/bin_funct_annotations/ -name gff` || \
    (echo "Sample: "$SAMPLE" failed at 7_BIN_FUNCT_ANNOT/">> ${SAMPLE}_binning.failed)
test -s `find 7_BIN_FUNCT_ANNOT/${SAMPLE}/bin_funct_annotations/ -name gff` && \
    (rm 7_BIN_FUNCT_ANNOT/${SAMPLE}/prokka_out/ -r)

#kill $pid1
#kill $pid2
rm -f 2_cleandata/${SAMPLE}_clean_1.fastq 2_cleandata/${SAMPLE}_clean_2.fastq 
touch ${SAMPLE}_binning.ok
