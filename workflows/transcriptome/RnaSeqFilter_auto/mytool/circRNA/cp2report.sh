#!/bin/bash

for i in `ls $1`
  do
  newname=${i/.DE_lncRNA_target_id/}
  echo $newname
  cp $1/$i/GO_enrichment_pvalue_barplot.pdf $2/result/CircRNA/Enrichment/$i/

  cp $1/$i/KEGG_enrichment_pvalue_barplot.pdf $2/result/CircRNA/Enrichment/$i/

  cp $1/$i/GO.richfactor.pdf $2/result/CircRNA/Enrichment/$i/

  cp $1/$i/KEGG.richfactor.pdf $2/result/CircRNA/Enrichment/$i/

  done