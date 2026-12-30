protein=$1
name=$2
/PERSONALBIO/work/genome/g00/software/local/bin/blastp -query $protein -db /PERSONALBIO/work/genome/g01/database/Fungi/P450/FungalP450s.fasta -out ${name}.p450.blast -num_descriptions 1 -outfmt 0 -num_threads 8
perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/xml_blast_parser.pl ${name}.p450.blast ${name}.p450.result.xls
cat ${name}.p450.result.xls |awk 'NR>1{print $1}' |sort |uniq |wc -l > p450_number
