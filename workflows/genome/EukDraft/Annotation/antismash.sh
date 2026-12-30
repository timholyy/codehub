name=$1
cp ../../4_Assembly/${name}.scaffolds.fna ${name}.fasta
cp ../../5_FunctionalElements/10_Final_result/${name}.final.gff3 .
source /PERSONALBIO/work/genome/g00/software/local/anaconda3/bin/activate  antismash
antismash --taxon fungi  --cb-general  --cb-subclusters --cb-knownclusters --genefinding-gff3 ${name}.final.gff3  --output-dir ./antismash  ${name}.fasta
/PERSONALBIO/work/genome/g00/software/local/anaconda3/bin/conda deactivate
/PERSONALBIO/work/genome/g00/software/local/bin/python3 /PERSONALBIO/work/genome/g04/bin/GeneCloud/getAntismashTable.py antismash/index.html  | sed "s/\&nbsp//g" |sed "s/\//;/g" |sed "/^$/d" |sed "s/Region/${name}\tRegion/g" |sed "s/${name}\tRegion\tType/SeqID\tRegion\tType/g"|awk -F "\t" '{print NR"\t"$1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6" "$7"\t"$8}' |sed "/SeqID/d" |sort -u -k 3|sort -k 1 -n  |cut -f 2-8 |sed "1iSeqID\tRegion\tType\tFrom\tTo\tMost similar known cluster\tSimilarity" | sed "s/\t \t/\t-\t-/g" >antismash.xls

#/PERSONALBIO/work/genome/g00/software/local/bin/python3 /PERSONALBIO/work/genome/g04/bin/GeneCloud/getAntismashTable.py antismash/index.html  |sed "s/\&nbsp//g" |sed "s/\//;/g" |sed "/^$/d" |sed "s/Region/Wu2022_1\tRegion/g" |sed "s/Wu2022_1\tRegion\tType/SeqID\tRegion\tType/g"|awk -F "\t" '{print NR"\t"$1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6" "$7"\t"$8}' |sed "/SeqID/d" |sort -u -k 3|sort -k 1 -n  |cut -f 2-8 |sed "1iSeqID\tRegion\tType\tFrom\tTo\tMost similar known cluster\tSimilarity" | sed "s/\t \t/\t-\t-/g" >antismash.xls
