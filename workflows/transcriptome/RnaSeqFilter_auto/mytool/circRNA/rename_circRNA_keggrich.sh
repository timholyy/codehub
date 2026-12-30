#!/bin/bash

for i in `ls $1`
  do
  newname=${i/.DE_lncRNA_target_id/}
  echo $newname
  cp $1/$i/KEGG.richfactor.pdf $1/$i/richfactor.pdf
  cp $1/$i/KEGG.richfactor.png $1/$i/richfactor.pdf.png
  done