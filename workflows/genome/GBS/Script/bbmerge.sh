#!/bin/bash
name=$1

bbmerge=/PERSONALBIO/Publicsoftware/bbmap/bbmerge.sh
seqkit=/PERSONALBIO/Publicsoftware/bin/seqkit
seqtk=/PERSONALBIO/Publicsoftware/seqtk/seqtk-1.3/seqtk
bioawk=/PERSONALBIO/Publicsoftware/bioawk/bioawk

${bbmerge} -Xmx400m in1=../2_HQData/${name}_HQ_R1.fq.gz in2=../2_HQData/${name}_HQ_R2.fq.gz out=${name}.Comb.fq.gz outu1=${name}.Solo.1.fq.gz outu2=${name}.Solo.2.fq.gz

${seqkit} concat <(zcat ${name}.Solo.1.fq.gz) <(zcat ${name}.Solo.2.fq.gz | ${seqtk} seq -r) | bioawk -cfastx '{ print "@"$name"\n"$seq"\n+\n"$qual }' | gzip -c > ${name}.Solo.fq.gz && rm -f ${name}.Solo.[12].fq.gz

cat ${name}.Comb.fq.gz ${name}.Solo.fq.gz > ${name}.cor.fq.gz && rm -f ${name}.Comb.fq.gz ${name}.Solo.fq.gz
${bioawk} -cfastx '{a=""; b=300-length($seq); for(c=0;c<b;c++) a=a"A"}{print "@" $name "\n" $seq""a "\n+\n" $qual""a }' ${name}.cor.fq.gz | gzip -c > ${name}.fq.gz && rm -f ${name}.cor.fq.gz
