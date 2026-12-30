#!/bin/bash

if [ $# != 1 ]
then
	echo -e "Usage\n\tsh $0 filter_dir\n"
	exit 1
fi

filter_dir=$1
script_path=$(cd $(dirname "$0"); pwd)

cd $filter_dir/Raw_Data/
mkdir $filter_dir/FastQC
ls *R1.fastq.gz | sed 's/_R1.fastq.gz//' |awk '{print "md5sum  "$0"_R1.fastq.gz > "$0"_R1.fastq.gz.md5 && md5sum  "$0"_R2.fastq.gz > "$0"_R2.fastq.gz.md5 && fastq_stat "$0"_R1.fastq.gz "$0"_R2.fastq.gz "$0""}' > stat_md5.sh
ls *.fastq.gz |xargs| awk '{print "perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib//RawdataQC/run_fastqc/run_fastqc.pl "$0" -o ../FastQC"}' >fastqc.sh
#Quick_Bsub.pl -i stat_md5.sh -o LOG -p 2 -name fastq_stat
Quick_Sbatch.pl -i stat_md5.sh -o LOG -n 2 -J fastq_stat
#Quick_Bsub.pl -i fastqc.sh -o LOG -p 2 -name  FastQC
Quick_Sbatch.pl -i fastqc.sh -o LOG -n 8 -J  FastQC 

cd ../Clean_cutData/
ls *clean_R1.fq.gz | sed 's/_clean_R1.fq.gz//' |awk '{print "md5sum  "$0"_clean_R1.fq.gz > "$0"_clean_R1.fq.gz.md5 && md5sum  "$0"_clean_R2.fq.gz > "$0"_clean_R2.fq.gz.md5 && fastq_stat "$0"_clean_R1.fq.gz "$0"_clean_R2.fq.gz "$0""}' > stat_md5.sh

#Quick_Bsub.pl -i stat_md5.sh -o LOG -p 2 -name fastq_stat
Quick_Sbatch.pl -i stat_md5.sh -o LOG -n 2 -J  fastq_stat

perl $script_path/merge_summary.pl -clean $filter_dir/Clean_cutData -raw $filter_dir/Raw_Data/ -o  $filter_dir/Stat/
