#!/bin/bash

if [ $# != 1 ]
then
	echo -e "Usage\n\tsh $0 filter_dir\n"
	exit 1
fi

filter_dir=$1
script_path=$(cd $(dirname "$0"); pwd)

cd $filter_dir/Raw_Data/
ls *R1.fastq.gz | sed 's/_R1.fastq.gz//' |awk '{print "fastq_stat "$0"_R1.fastq.gz "$0"_R2.fastq.gz "$0".fastq_stat"}' > stat_md5.sh
#Quick_Bsub.pl -i stat_md5.sh -o LOG -p 1 -name fastq_stat -q psnpublic
sh stat_md5.sh
cd ../Clean_cutData/
ls *clean_R1.fq.gz | sed 's/_clean_R1.fq.gz//' |awk '{print "fastq_stat "$0"_clean_R1.fq.gz "$0"_clean_R2.fq.gz "$0".fastq_stat"}' > stat_md5.sh
sh stat_md5.sh
#Quick_Bsub.pl -i stat_md5.sh -o LOG -p 1 -name fastq_stat -q psnpublic 

perl $script_path/merge_summary.pl -clean $filter_dir/Clean_cutData -raw $filter_dir/Raw_Data/ -o  $filter_dir/Clean_cutData
rm -f $filter_dir/Clean_cutData/*fastq_stat.summary $filter_dir/Raw_Data/*fastq_stat.summary
