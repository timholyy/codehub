#!/bin/bash

if [[ ! $1 || ! $2 ]]
then
  echo -e "Error:"
  echo -e "\tplease input Clean_cutData dir and item\n"
  exit
fi

number=0
for i in `ls $1/*R1.fq.gz`
  do
  fq1[$number]=$i
  number=$number+1
  done

number=0
for i in `ls $1/*R2.fq.gz`
  do
  fq2[$number]=$i
  number=$number+1
  done

fq1_str=`echo "${fq1[@]}"`
fq2_str=`echo "${fq2[@]}"`

fq1_str=${fq1_str// /,}
fq2_str=${fq2_str// /,}

echo "bsub.sh $2 \"/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/software/trinityrnaseq-Trinity-v2.5.1/Trinity  --seqType fq --max_memory 50G --left ${fq1_str} --right ${fq2_str} --min_kmer_cov 2 --CPU 10\""
