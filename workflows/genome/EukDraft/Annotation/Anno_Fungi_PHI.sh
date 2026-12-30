protein=`realpath $1`
name=$2
Phi_DB="/PERSONALBIO/work/genome/g01/database/Fungi/PHI/phi-base_20230505.dmnd";
/PERSONALBIO/work/genome/g00/software/local/bin/diamond blastp --query ${protein} --db $Phi_DB --out ${name}.fmt0.out --evalue 1e-6 --max-target-seqs 1 --outfmt 0 --threads 10 --salltitles
perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/xml_blast_parser.pl ${name}.fmt0.out phi.xls
awk 'NR>1{print $1}' phi.xls |sort |uniq |wc -l > phi_number
python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/plot_bar.py -p phi.xls -o phi.png
python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/plot_bar.py -p phi.xls -o phi.pdf
