protein=$1
name=$2

/PERSONALBIO/work/genome/g00/software/local/bin/diamond blastp --query $protein --db /PERSONALBIO/work/genome/g01/database/NCBI/NR/Fungi/Fungi.fa.dmnd --out ${name}.blastnr_fmt0.blast --evalue 1e-6 --max-target-seqs 1 --outfmt 0 --threads 10 --salltitles
perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/xml_blast_parser.pl ${name}.blastnr_fmt0.blast ${name}.blastnr_fmt0.result.xls
sed -i 's/\x01/ /g' ${name}.blastnr_fmt0.result.xls


cp ${name}.blastnr_fmt0.result.xls raw.xls
cat ${name}.blastnr_fmt0.result.xls |awk 'NR>1{print $1}' |sort |uniq |wc -l > blastnr_number
python /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nr/cut_nr_desc.py  ${name}.blastnr_fmt0.result.xls

#cat ${name}.blastnr_fmt0.result.xls |sed "s/\[/;/g" |sed "s/\]/;/g"| awk -F ';'  '{print $2}' |cut -d " " -f 1  |sed "s/ $//g" | sed "s/ /_/g"|sort | uniq -c | sort -n -r |head -5 |sed "s/\./_/g"|awk '{print $2"\t"$1}' >nr.species.txt
cat *.blastnr_fmt0.result.xls |sed "1d"|sed "s/\] .*//g"|sed "s/\]\t.*//g"| sed "s/.* \[//g" |sed "s/\[//g"|awk  '{print $1}'  |cut -d " " -f 1  |sed "s/ $//g" | sed "s/ /_/g"|sed "s/^ //g"|sed "/^$/d"|sort | uniq -c | sort -n -r |head -5 |sed "s/\./_/g"|awk '{print $2"\t"$1}' >nr.species.txt


Rscript /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nr/nr.species.r  nr.species.txt nr.species



