#!/bin/sh
indir=$1
outdir=$2
tmpdir=$3
cat $indir/02_Filter/Clean_cutData/*.summary|awk -F "\t" '{if(!a[$1]++)print}'|awk '{print $1"\t"$2"\t"$3"\t"$12"\t"$6"\t"$11"\t"$13}' > $outdir/1_rawDataQC/1.1_rawSummary/rawdata_info.xls
cat $indir/02_Filter/Clean_cutData/*.summary|awk -F "\t" '{if(!a[$1]++)print}'|cut -f 1,14,15,26,27 > $outdir/1_rawDataQC/1.2_cleanSummary/cleandata_info.xls 
sample=`grep 'samples=' $indir/config/config.ini|sed 's/samples=//'`
for s in ${sample[*]}; do
    sed -n '/>>Per base sequence quality/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R1_fastqc/fastqc_data.txt |grep -v '>>\|#' > $tmpdir/${s}_R1_fastqc.Per_base_sequence_quality
    sed -n '/>>Per base sequence quality/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R2_fastqc/fastqc_data.txt |grep -v '>>\|#' > $tmpdir/${s}_R2_fastqc.Per_base_sequence_quality
    cat $tmpdir/${s}_R1_fastqc.Per_base_sequence_quality $tmpdir/${s}_R2_fastqc.Per_base_sequence_quality > $tmpdir/${s}_Per_base_sequence_quality

    sed -n '/>>Per base sequence content/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R1_fastqc/fastqc_data.txt |grep -v '>>\|#' > $tmpdir/${s}_R1_fastqc.Per_base_sequence_content
    sed -n '/>>Per base sequence content/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R2_fastqc/fastqc_data.txt |grep -v '>>\|#' > $tmpdir/${s}_R2_fastqc.Per_base_sequence_content
    cat $tmpdir/${s}_R1_fastqc.Per_base_sequence_content $tmpdir/${s}_R2_fastqc.Per_base_sequence_content > $tmpdir/${s}_Per_base_sequence_content

    sed -n '/>>Per sequence quality scores/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R1_fastqc/fastqc_data.txt |grep -v '>>\|#' > $tmpdir/${s}_R1_fastqc.Per_sequence_quality_scores
    sed -n '/>>Per sequence quality scores/,/>>END_MODULE/p' $indir/02_Filter/FastQC/${s}_R2_fastqc/fastqc_data.txt |grep -v '>>\|#' > $tmpdir/${s}_R2_fastqc.Per_sequence_quality_scores
    cat $tmpdir/${s}_R1_fastqc.Per_sequence_quality_scores $tmpdir/${s}_R2_fastqc.Per_sequence_quality_scores > $tmpdir/${s}_Per_sequence_quality_scores
done

