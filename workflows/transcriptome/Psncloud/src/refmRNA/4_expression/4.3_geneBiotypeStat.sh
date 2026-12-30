indir=$1
outdir=$2
tmpdir=$3

awk '{for(i=1;i<=NF;i=i+1){a[NR,i]=$i}}END{for(j=1;j<=NF;j++){str=a[1,j];for(i=2;i<=NR;i++){str=str"\t"a[i,j]}print str}}' ${indir}/05_Expression/geneBiotype.stat.txt > ${outdir}/4_expression/4.3_geneBiotypeStat/geneBiotype.stat.xls
