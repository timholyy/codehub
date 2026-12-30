#!/bin/bash

rm 09_DESeq/target/miRNA_target.sh
for i in `ls $1/*.list`
  do
  if [[ $i == *"DOWN.list" || $i == *"UP.list" ]]
  then
    continue
  fi
  echo $i
  basename=`basename $i`
  pair=${basename/.list/}
  echo "gunzip -dc 09_DESeq/target/miRNA_mRNA/miRNA_target.txt.gz | awk -f /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/AutoProcess_wlp/miRNA_target/target_list1.awk $i - > 09_DESeq/target/miRNA_mRNA/$pair.miRNA_target.txt " >> 09_DESeq/target/miRNA_target.sh
  echo "awk -F \"\t\" 'NR==FNR{if(NR==1){print \"miRNA\\t\"\$0}else{a[\$1]=\$0}}NR!=FNR{if(a[\$2]){print \$1\"\\t\"a[\$2]}}' $2 09_DESeq/target/miRNA_mRNA/$pair.miRNA_target.txt|less -S > 09_DESeq/target/Enrichment/$pair/gene.xls" >> 09_DESeq/target/miRNA_target.sh
  echo "perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/write_excel.pl -i 09_DESeq/target/Enrichment/$pair/gene.xls -o 09_DESeq/target/Enrichment/$pair/gene.xlsx" >> 09_DESeq/target/miRNA_target.sh
  done