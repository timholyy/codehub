#!/bin/sh
echo -e "indir <- \"$1/05_Expression\"\noutdir <- \"$2/4_expression/4.5_correlation/example/output/\"\nexp <- \"fpkm\"\nmap <- \"map.tsv\"\nscale <- \"none\"\nclustering_distance <- \"euclidean\"\nclustering_method \<- \"average\"\ncor_method \<- \"pearson\" " >$2/4_expression/4.5_correlation/example/4.5_correlation_default_conf
