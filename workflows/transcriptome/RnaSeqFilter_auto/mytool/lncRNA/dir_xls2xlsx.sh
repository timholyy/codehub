#!/bin/bash

for i in `ls $1/*.$2`
  do
  filename=`basename $i`
  echo $i
  newname=${filename}
  newname=`echo ${newname/.$2/.xlsx}`
  echo $newname
  perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/write_excel.pl -i $i -o $1/$newname
  done
