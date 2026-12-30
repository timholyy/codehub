#!bin/bash

for i in `ls $1/*_vs_*.p*`
  do
  echo $i
  basename=`basename $i`
  newname1=${basename/pdf/heatmap_group.pdf}
  newname2=${newname1/png/heatmap_group.png}
  cp $i $2/$newname2
  done
