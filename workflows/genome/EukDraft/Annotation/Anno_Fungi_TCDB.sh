protein=`realpath $1`
name=$2
#tcdb_DB="/PERSONALBIO/work/genome/g01/database/Fungi/TCDB/tcdb_20200629.dmnd"
tcdb_DB_current="/PERSONALBIO/work/genome/g01/database/Fungi/TCDB/Release_20220726/tcdb_20200726.dmnd"
/PERSONALBIO/work/genome/g00/software/local/bin/diamond blastp --query ${protein} --db $tcdb_DB_current --out ${name}.fmt0.out --evalue 1e-6 --max-target-seqs 1 --outfmt 0 --threads 10 --salltitles

perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/xml_blast_parser.pl ${name}.fmt0.out tcdb.xls
awk 'NR>1{print $1}' tcdb.xls |sort |uniq |wc -l > tcdb_number

cat /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/tcdb/tcdb.class.txt |while read i m;do echo -e "${i}\t${m}(`grep -c "|${i}" tcdb.xls`)\t`grep -c "|${i}" tcdb.xls`" ;done |awk -F "\t" '{if ($3 != 0 ){print $0}}' >tcdb.summary
Rscript /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/tcdb/tcdb.plot.R tcdb.summary
sed -i "1i class\tfunction\tnumber" tcdb.summary
cat /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/tcdb/tcdb.subclass.txt |while read i m;do echo -e "${i}\t${m}(`grep -c "|${i}" tcdb.xls`)\t`grep -c "|${i}" tcdb.xls`" ;done |awk -F "\t" '{if ($3 != 0 ){print $0}}' >tcdb.subclass.summary

Rscript /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/tcdb/tcdb.subplot.R tcdb.subclass.summary
sed -i "1i subclass\tfunction\tnumber" tcdb.subclass.summary


#perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/xml_blast_parser.pl ${name}.fmt0.out tcdb.xls
#awk 'NR>1{print $1}' tcdb.xls |sort |uniq |wc -l > tcdb_number
#python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/plot_bar.py -t tcdb.xls -o tcdb.png
#python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/plot_bar.py -t tcdb.xls -o tcdb.pdf
