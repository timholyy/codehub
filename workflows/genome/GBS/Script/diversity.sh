#!/bin/bash
vcf=$1
pop_map=$2
/PERSONALBIO/work/genome/g00/software/biosoftware/stacks/stacks-1.48/populations -V ${vcf} -M ${pop_map} -t 16 --fstats --min_maf 0.05 -O diversity
mkdir 10_GeneticDiversity 
cat diversity/*.sumstats_summary.tsv | awk -v FS="\t" -v OFS="\t" '{if($0~/^# All/) exit;else print $1,$3,$9,$12,$15,$18,$21,$24}' > 10_GeneticDiversity/GeneticDiversity.xls
mkdir 11_HaplotypeDiversity 
cat diversity/*.hapstats.tsv | awk -v FS="\t" -v OFS="\t" '{if($0!~/^#/) print $2,$5,$6,$7,$11,$14;else if($0~/^# Batch ID/) print $2,$5,$6,$7,$11,$14;else print $0}' > 11_HaplotypeDiversity/HaplotypeDiversity.xls
mkdir 12_Fst 
cp diversity/*.fst_summary.tsv 12_Fst/Fst.xls
