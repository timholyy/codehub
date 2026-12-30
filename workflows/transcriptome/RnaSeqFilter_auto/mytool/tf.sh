#!/bin/bash

if [[ ! $1 || ! $2 || ! $3 || ! $4 || ! $5 ]]
then
	echo "Options: "
	echo "  please input cds fasta and annotation.xls and outdir and species and description col"
	echo "  sh tf.sh cds anno 09_TFs species 13"
	exit
fi


if [ $4 = "animal" ]
then
  db="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/TFDB/Animal/ALL_animal_transcription_factors.fasta.dmnd"
else
  db="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/TFDB/Plants/PlantTFDB-all_TF_pep.fas.dmnd"
fi


diamond blastx -q $1 -d $db -e 0.00001 -f 6 -p 20 --more-sensitive -o $3/blast.out --max-target-seqs 1

perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/TFDB/TF.pl $3/blast.out $4 $3/TF.txt
cut -f 1,$5 $2|awk -F "\t" 'FNR==NR{a[$1]=$3}FNR<NR{if(a[$1])print $1"\t"a[$1]"\t"$2}' $3/TF.txt -|less -S > $3/TF.out.txt
cut -f 1,3,4 /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/TFDB/TF.table.head |cat - $3/TF.out.txt > $3/TF.detail.xls
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $3/TF.detail.xls -o $3/TF.detail.xlsx
cut -f 2 $3/TF.out.txt|perl -ne 'chomp $_;$hash{$_}++;END{foreach (keys %hash){print $_,"\t",$hash{$_},"\n"}}' |sort -k 2nr|less -S > $3/TF.count.txt
cat /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/TFDB/TF.count.head $3/TF.count.txt > $3/TF.family.count.xls
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $3/TF.family.count.xls -o $3/TF.family.count.xlsx
Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/Database/TFDB/TF_Family.R $3/TF.family.count.xls $3/TF.count
