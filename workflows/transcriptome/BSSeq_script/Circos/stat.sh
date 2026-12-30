sample=$1
cd $sample
awk 'BEGIN{FS=OFS="\t"}$3=="+"&&($4+$5)>0{print $1,$2-1,$2,$6"|"$7,$4,$3,$2-1,$2,$5 >> "Methylation.plus.Coverage.bed"}$3=="-"&&($4+$5)>0{print $1,$2-1,$2,$6"|"$7,$4,$3,$2-1,$2,$5 >> "Methylation.negative.Coverage.bed"}' ../../../03_Methylation/Sorted/${sample}_sorted.cx.txt


#sort Methylation.negative.Coverage.bed -k1,1 -k2,2n -S 20G -T ./> sort_negative  
#sort Methylation.plus.Coverage.bed -k1,1 -k2,2n -S 20G -T ./ > sort_plus 

bedtools map -a ../genome.sorted.bed -b Methylation.negative.Coverage.bed -c 5 >negative.Covered.txt
bedtools map -a ../genome.sorted.bed -b Methylation.negative.Coverage.bed -c 9 >negative.Uncover.txt
bedtools map -a ../genome.sorted.bed -b Methylation.plus.Coverage.bed -c 5 >plus.Covered.txt
bedtools map -a ../genome.sorted.bed -b Methylation.plus.Coverage.bed -c 9 >plus.Uncover.txt

#对每一个覆盖度进行计算
awk 'BEGIN{FS=OFS="\t"}FNR==NR{a[FNR]=$0}FNR<NR{split(a[FNR],b,"\t");if($4+b[4]!=0){c=b[4]/($4+b[4])}else{c=0};print $1,$2,$3,c}' negative.Covered.txt negative.Uncover.txt > neg 
awk 'BEGIN{FS=OFS="\t"}FNR==NR{a[FNR]=$0}FNR<NR{split(a[FNR],b,"\t");if($4+b[4]!=0){c=b[4]/($4+b[4])}else{c=0};print $1,$2,$3,c}' plus.Covered.txt plus.Uncover.txt > pos 

#最后进合并
awk 'BEGIN{FS=OFS="\t"}FNR==NR{a[FNR]=$4}FNR<NR{print $0","a[FNR]}' pos neg> 1D.Methyl.stranded.Cov.txt 
