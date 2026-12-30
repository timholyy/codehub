#!/bin/sh
input_Path=$1
output_Path=$2
group_file=$3
        miniconda_r=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/bin
        qiime2_23_2=/PERSONALBIO/work/microbio/m00/software/biosoftware/miniconda3/envs/qiime2-2023.2
source $miniconda_r/deactivate
source $miniconda_r/activate  $qiime2_23_2
rm output_Path/* -rf
all_sample=$(cat $group_file |awk -F '\t' 'NR>1{x[$3]++;} END{for(i in x) print(i "\t" x[i])}' | awk -F "\t" '{sum+=$2}END{print sum+1}')
cut -f1-${all_sample} ${input_Path}/taxa_table_species_RC.tsv > ${output_Path}/taxa_table_species_RC.tsv
biom convert -o ${output_Path}/taxa_table_species_RC.biom -i ${output_Path}/taxa_table_species_RC.tsv --table-type="Taxon table"  --to-hdf5
qiime tools import --input-path ${output_Path}/taxa_table_species_RC.biom --type 'FeatureTable[Frequency]' --input-format BIOMV210Format  --output-path ${output_Path}/taxa_table_species_RC.qza
min_seqs=`for((i=2;i<=${all_sample};i++)); do sed '1d' ${input_Path}/taxa_table_species_RC.tsv | awk -F "\t" 'BEGIN{sum=0}{sum+=$"'"$i"'"}END{print sum}'; done | sort -n | head -1`
rarefy_depth=$[min_seqs*95/100]
qiime diversity alpha-rarefaction --i-table ${output_Path}/taxa_table_species_RC.qza --p-metrics chao1 shannon observed_features --p-max-depth $rarefy_depth --m-metadata-file ${group_file} --o-visualization ${output_Path}/alpha-rarefaction
qiime tools export --input-path ${output_Path}/alpha-rarefaction.qzv --output-path ${output_Path}/alpha_rarefaction_plots
