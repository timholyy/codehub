###
#$1:genome.fasta
#$2:gene.gtf
#$3:specis,select from supported_species.csv
#$4:outdir
#$5:cds.fasta
#$5:swissprot.gz
species=$3
outdir=$4
cdsfa=$5
swissprot=$6
if [ ! -d ${outdir} ]; then
    mkdir -p ${outdir}
fi
#GO
diamond makedb --in $swissprot -p 60 -d ${outdir}"/"swissprot
gffread -w ${outdir}"/"${species}.gene.fa -g $1 $2
diamond blastx -d ${outdir}"/"swissprot.dmnd -q ${outdir}"/"${species}.gene.fa -k 1 -e 0.00001 -o ${outdir}"/"${species}.gene.m8

sort -k1,1 -u ${outdir}"/"${species}.gene.m8 | awk -F '\t' '{split($1,a,",");split($2,b,".");print a[1]"\t"b[1]}' > ${outdir}"/"${species}.gene.m8.unique
awk -F "\t" 'NR==FNR{a[$1]=$2}NR!=FNR{if($2 in a) print $1"\t"a[$2]}' \
    /PERSONALBIO/work/singlecell/s02/software/script/genome/enrich/idmapping.tb.cor ${outdir}"/"${species}.gene.m8.unique \
    | awk -F "\t" '{split($2,a,"; ");for(i in a) print $1"\t"a[i]}' \
    | awk -F "\t" '{gsub("\\.1$","",$1);print $1"\t"$2}' > ${outdir}"/"${species}.gene.GO.txt
awk -F "\t" 'NR==FNR{a[$3]=$6;b[$3]=$8}NR!=FNR{if($2 in a) print $1"\t"$2"\t"a[$2]"\t"b[$2]}' \
    /PERSONALBIO/work/singlecell/s02/software/script/genome/enrich/gene2go ${outdir}"/"${species}.gene.GO.txt > ${outdir}"/"${species}.GO.txt


#KEGG
seqkit translate ${cdsfa} --trim > ${outdir}"/"${species}.cds.pep.fa
diamond makedb --in /PERSONALBIO/work/singlecell/s02/software/script/genome/enrich/KOBAS_3.0/seq_pep/${species}.pep.fasta -d ${outdir}"/"${species}.pep.fasta
diamond blastp -q ${outdir}"/"${species}.cds.pep.fa -d ${outdir}"/"${species}.pep.fasta.dmnd -o ${outdir}"/"${species}.ko.m8
kobas-annotate -i ${outdir}"/"${species}.ko.m8 -t blastout:tab -s dct \
    -o ${outdir}"/"kegg.annotate.tmp.all -k /PERSONALBIO/work/singlecell/s02/software/script/genome/enrich/KOBAS_3.0
kobas-identify -f ${outdir}"/"kegg.annotate.tmp.all -o ${outdir}"/"kegg.identify.tmp \
    -p K -m h -b ${outdir}"/"kegg.annotate.tmp.all -k /PERSONALBIO/work/singlecell/s02/software/script/genome/enrich/KOBAS_3.0
awk -F "\t" '{split($8,a,"|");for(i in a) {print a[i]"\t"$3"\t"$1}}' ${outdir}"/"kegg.identify.tmp > ${outdir}"/"${species}.KEGG.txt
