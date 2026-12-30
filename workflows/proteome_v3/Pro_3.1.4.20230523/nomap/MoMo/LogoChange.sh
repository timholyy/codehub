#!/bin/bash

for i in `grep 'MOTIF' momo.txt|awk '{print$2}'`;do
    mv $i.png $i-bits.png
    grep -F ${i//x/\.} motif_detail.txt
    linenum=$(grep -F ${i//x/\.} motif_detail_count.txt|cut -f 2)
    grep -A $linenum -F ${i//x/\.} motif_detail.txt|sed -n '2,$p' > TmplogoSeq.txt
    weblogo -f TmplogoSeq.txt -o $i.png -F png -A protein -U probability -s large --first-index -6 --number-interval 1 --show-yaxis YES --fineprint '' --errorbars NO --reverse-stacks YES --color-scheme chemistry  --number-fontsize 8 --resolution 300 --scale-width YES
done
