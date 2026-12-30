#!/bin/bash

for i in `ls $1/$2`
  do
  filename=`basename $i`
  dirname=`dirname $i`
  perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/write_excel.pl -i $i -o $dirname/$filename.xlsx
  done
