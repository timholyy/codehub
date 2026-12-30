#!/bin/bash

rm 09_DESeq/target/Enrichment.sh
for i in `ls $1/*vs*`
  do
  basename=`basename $i`
  echo "perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Enrichment/Gene_enrichment/Gene_enrichment.pl -o 09_DESeq/target/Enrichment/$basename -Annotation $2 -l $i -org $3" >>09_DESeq/target/Enrichment.sh
  done