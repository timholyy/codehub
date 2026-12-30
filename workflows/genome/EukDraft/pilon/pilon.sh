#!/bin/bash
#SBATCH -J pilon-euk-draft
#SBATCH -p Batch4
#SBATCH -n 1
#SBATCH -c 6
#SBATCH -e pilon-euk-draft.%j.e
#SBATCH -o pilon-euk-draft.%j.o

tag=LJ2
fna=need_seq.fasta
echo -e "PE400\t${tag}.SOAP_cor_R1.fq.gz\t${tag}.SOAP_cor_R2.fq.gz\tP" > lib
perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/pilon/pilon_PE.pl ${fna} lib ${tag}
