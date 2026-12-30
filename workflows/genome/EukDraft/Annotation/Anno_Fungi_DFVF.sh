protein=`realpath $1`
name=$2
DFVF_DB="/PERSONALBIO/work/genome/g01/database/Fungi/DFVF/DFVF_20230505.dmnd"
/PERSONALBIO/work/genome/g00/software/local/bin/diamond blastp --query ${protein} --db $DFVF_DB --out ${name}.fmt0.out --evalue 1e-6 --max-target-seqs 1 --outfmt 0 --threads 10 --salltitles
perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/xml_blast_parser.pl ${name}.fmt0.out dfvf.xls
awk 'NR>1{print $1}' dfvf.xls |sort |uniq |wc -l > dfvf_number
