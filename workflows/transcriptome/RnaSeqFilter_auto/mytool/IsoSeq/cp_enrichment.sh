#!/bin/bash

for i in `ls $1`
  do
  if [[ $i != *"_vs_"* ]]
  then
    continue
  fi
  basename=`basename $i`
#  cp $1/$i/GO.richfactor.png report/images/Enrichment/$basename.GO.richfactor.png
  cp $1/$i/KEGG.richfactor.png report/images/Enrichment/$basename.richfactor.png
  done
