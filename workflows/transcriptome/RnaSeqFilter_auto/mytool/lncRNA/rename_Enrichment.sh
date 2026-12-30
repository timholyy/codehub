#!/bin/bash

for i in `ls $1`
  do
  pair_name=${i}".DE_lncRNA_target_id"
  echo $pair_name

  mv $1/$i $1/$pair_name
  for j in `ls $1/$pair_name/KEGG*.p*`
    do
    base=`basename $j`
    cp $j $1/$pair_name/${i}_${base}
    done

  for j in `ls $1/$pair_name/GO*.p*`
    do
    base=`basename $j`
    cp $j $1/$pair_name/${i}_${base}
    done
  done

rename top10 classic_10_all $1/*/topGO*