#!/bin/sh
cat $1/02_Filter/Clean_cutData/*.summary|sed -n 'n;p'|awk '{print $1"\t"$2"\t"$3"\t"$12"\t"$6"\t"$11"\t"$13}' > $2/1_rawDataQC/1.1_rawSummary/example/rawdata_info.xls
cat $1/02_Filter/Clean_cutData/*.summary|sed -n 'n;p'|cut -f 1,14,15,26,27 > $2/1_rawDataQC/1.2_cleanSummary/example/cleandata_info.xls 
cat $1/config/raw_fastq.txt|awk '{print $1}' > $1/config/sample
mkdir $1/02_Filter/pre_json
for s in `cat $1/config/sample`; do
    sed -n '/>>Per base sequence quality/,/>>END_MODULE/p' $1/02_Filter/FastQC/${s}_R1_fastqc/fastqc_data.txt |grep -v '>>\|#' > $1/02_Filter/FastQC/${s}_R1_fastqc/Per_base_sequence_quality
    sed -n '/>>Per base sequence quality/,/>>END_MODULE/p' $1/02_Filter/FastQC/${s}_R2_fastqc/fastqc_data.txt |grep -v '>>\|#' > $1/02_Filter/FastQC/${s}_R2_fastqc/Per_base_sequence_quality
    cat $1/02_Filter/FastQC/${s}_R1_fastqc/Per_base_sequence_quality $1/02_Filter/FastQC/${s}_R2_fastqc/Per_base_sequence_quality > $1/02_Filter/pre_json/${s}_Per_base_sequence_quality

    sed -n '/>>Per base sequence content/,/>>END_MODULE/p' $1/02_Filter/FastQC/${s}_R1_fastqc/fastqc_data.txt |grep -v '>>\|#' > $1/02_Filter/FastQC/${s}_R1_fastqc/Per_base_sequence_content
    sed -n '/>>Per base sequence content/,/>>END_MODULE/p' $1/02_Filter/FastQC/${s}_R2_fastqc/fastqc_data.txt |grep -v '>>\|#' > $1/02_Filter/FastQC/${s}_R2_fastqc/Per_base_sequence_content
    cat $1/02_Filter/FastQC/${s}_R1_fastqc/Per_base_sequence_content $1/02_Filter/FastQC/${s}_R2_fastqc/Per_base_sequence_content > $1/02_Filter/pre_json/${s}_Per_base_sequence_content

    sed -n '/>>Per sequence quality scores/,/>>END_MODULE/p' $1/02_Filter/FastQC/${s}_R1_fastqc/fastqc_data.txt |grep -v '>>\|#' > $1/02_Filter/FastQC/${s}_R1_fastqc/Per_sequence_quality_scores
    sed -n '/>>Per sequence quality scores/,/>>END_MODULE/p' $1/02_Filter/FastQC/${s}_R2_fastqc/fastqc_data.txt |grep -v '>>\|#' > $1/02_Filter/FastQC/${s}_R2_fastqc/Per_sequence_quality_scores
    cat $1/02_Filter/FastQC/${s}_R1_fastqc/Per_sequence_quality_scores $1/02_Filter/FastQC/${s}_R2_fastqc/Per_sequence_quality_scores > $1/02_Filter/pre_json/${s}_Per_sequence_quality_scores
done

python /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T07/bin/creat_json/per_base_quality.py $1/config/raw_fastq.txt $1/02_Filter/pre_json/ $2/1.3_perBaseQuality/example/input/data.json
python /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T07/bin/creat_json/per_base_sequence_content.py $1/config/raw_fastq.txt $1/02_Filter/pre_json/ $2/1.4_perBaseSeqContent/example/input/data.json
python /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T07/bin/creat_json/per_sequence_quality_scores.py $1/config/raw_fastq.txt $1/02_Filter/pre_json/ $2/1.5_perSeqQuality/example/input/data.json
