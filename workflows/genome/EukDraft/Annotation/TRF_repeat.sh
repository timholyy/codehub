name=$1
fna=$2

mkdir TRF
cd TRF
cp ${fna} ${name}.fasta
/PERSONALBIO/work/genome/g00/software/biosoftware/TRF/TRF-master/bin/trf ${name}.fasta  2 5 7 80 10 50 2000 -l 10  -d -m

#sed "1,15d" ${name}.fasta.2.5.7.80.10.50.2000.dat |sed "s/ /\t/g"|awk '{print "TRF"NR"\t"$0}' >trf.result.xls
cat *.fasta.2.5.7.80.10.50.2000.dat | sed '1,8d' | grep -v Parameters | sed '/^$/d' | sed 's/ /\t/g' | awk '{if ( $1 == "Sequence:" ) a=$2;else{print a"\t"$0}}' | awk '{print "TRF"NR"\t"$0}' >trf.result.xls
echo -e "Total\tmicrosatellites DNA\tminisatellites DNA\tsatellite DNA\n`wc -l trf.result.xls|cut -d " " -f 1 `\t`less -S trf.result.xls |awk '{if ($6 >1 && $6<7){print $0}}' |wc -l`\t`less -S trf.result.xls |awk '{if ($6 >14 && $6<66){print $0}}' |wc -l`\t`less -S trf.result.xls |awk '{if ($6 >99){print $0}}' |wc -l`" >trf.summary.xls
sed  -i "1i TRF\tStart\tEnd\tPeriod Size\tCopy Number\tConsensus Size\tPercent Matches\tPercent Indels\tScore\tA\tC\tG\tT\tEntropy(0-2)\tleft\treight"  trf.result.xls
