#!/bin/bash

for i in `ls $1/*$2.r`
  do
  filename=`basename $i`
  echo $filename
  dirname=`dirname $i`
  newname=${filename/\.r/.png.r}
  sed 's/pdf/png/g' $i > $dirname/$newname
#  sed -i 's/03_Map\/MapQC/analysis\/03_Map\/MapQC/g' $dirname/$newname
#  sed -i "s/png(.*\//png(\"\/YZGROUP4\/STORAGE\/personalbio\/Work\/Transcriptome\/T06\/zhangxq\/project\/Tnj201906061\/TPL201906522\/03_Map\/MapQC\//g" $dirname/$newname
  Rscript $dirname/$newname
  done
