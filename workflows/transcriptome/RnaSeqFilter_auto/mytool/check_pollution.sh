#!/bin/bash

if [[ ! $1 || ! $2 || ! $3 || ! $4 ]]
then
	echo -e "Error:\n\tplease input nr bam outdir and sample.\n"
	exit
fi

if [[ $1 = "nr" ]]
then 
  db="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/Database/NR/nr.dmnd"
  samtools fasta -0 $3/$4.unmapped.reads.fa -f 12 $2 > $3/$4.unmapped.reads.fa
  perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/Rand_blast_fa.pl -fq $3/$4.unmapped.reads.fa -o $3/$4.random.fa
  diamond blastx --db ${db} --out $3/$4.nr.blast.xml --outfmt 5 --quiet --query $3/$4.random.fa --evalue 1e-5 --max-target-seqs 5 --threads 16
fi


perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Annotation/blastXmlParser/blastXmlParser.pl $3/$4.nr.blast.xml $3/$4.nr.table
awk '{if(!a[$1]){print;a[$1]=1}}' $3/$4.nr.table |cut -f 1,7|sed 's/ \&gt.*//g' | sed 's/\t.*[|]/\t/g'|less >$3/$4.nr.tophit
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/TopSpeSta.pl $3/$4.nr.tophit > $3/$4.species.txt