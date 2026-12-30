#!/bin/bash
##gff-version 3\n#!gff-spec-version 1.21
if [[ ! $1 ]]
then
  echo -e "Error:\n\tplease input gff"
  exit
fi

gff3ToGenePred $1 GenePred
genePredToGtf file GenePred gtf
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/add_gene_type_to_gtf.pl -i gtf -o genome.gtf
