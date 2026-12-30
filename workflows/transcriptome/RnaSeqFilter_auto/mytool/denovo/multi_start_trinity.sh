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

pwd=`pwd`

for ((i=0;i<${#fq1[@]};i++));
  do
  cd $pwd
  filename=`basename ${fq1[$i]}`

  r1_abs_path=`readlink -f ${fq1[$i]}`
  r2_abs_path=`readlink -f ${fq2[$i]}`

  sample=${filename/_clean_R1.fq.gz/}
  mkdir $sample
  cd $sample

  bsub.sh $2"."$sample "/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/software/trinityrnaseq-Trinity-v2.5.1/Trinity  --seqType fq --max_memory 50G --left $r1_abs_path --right $r2_abs_path --min_kmer_cov 2 --CPU 5"
  done
