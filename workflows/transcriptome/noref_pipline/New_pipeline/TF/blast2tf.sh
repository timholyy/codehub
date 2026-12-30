cd $2
awk '$3>50{print}' blast.tf.txt > filtered.tf.txt
perl /PERSONALBIO/work/transcriptome/Datum/Database/TFDB/TF.pl filtered.tf.txt $1 TF.txt
cut -f 1 TF.txt|sed '1d' |awk '{print $1"\t"$1}' > protein2gene
awk 'FNR==NR{a[$1]=$2}FNR<NR{if(FNR==1)print;$1=a[$1];OFS="\t";print}' protein2gene TF.txt |sed '1,2d'|awk '{if(!a[$1]++)print}' > xx
cut -f 1,9 ../02_Annotation/Annotation.result.xls |awk -F "\t" 'FNR==NR{a[$1]=$3}FNR<NR{if(a[$1])print $1"\t"$1"\t"a[$1]"\t"$2}' xx -|less -S  > TF.out.txt
awk 'FNR==NR{a[$1]=$2}FNR<NR{if(FNR==1)print;$1=a[$1];OFS="\t";print}' protein2gene TF.txt |sed '1,2d'|awk '{if(!a[$1]++)print}' > xx
cut -f 1,9 ../02_Annotation/Annotation.result.xls |awk -F "\t" 'FNR==NR{a[$1]=$3}FNR<NR{if(a[$1])print $1"\t"$1"\t"a[$1]"\t"$2}' xx -|less -S  > TF.out.txt
cat /PERSONALBIO/work/transcriptome/Datum/Database/TFDB/TF.table.head TF.out.txt > TF.detail.xls
perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i TF.detail.xls -o TF.detail.xlsx
cut -f 3 TF.out.txt|perl -ne 'chomp $_;$hash{$_}++;END{foreach (keys %hash){print $_,"\t",$hash{$_},"\n"}}' |sort -k 2nr|less -S  > TF.count.txt
cat /PERSONALBIO/work/transcriptome/Datum/Database/TFDB/TF.count.head TF.count.txt > TF.family.count.xls
perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Tools/write_excel/write_excel.pl -i TF.family.count.xls -o TF.family.count.xlsx
Rscript /PERSONALBIO/work/transcriptome/Datum/Database/TFDB/TF_Family.R TF.family.count.xls TF.count
