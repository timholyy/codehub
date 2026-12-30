indir=$1
outdir=$2
tmpdir=$3

cat ${indir}/08_Structure/SNP/result.stat.txt| sed -n '1,/^$/p'|sed '/^$/d' |sed -n '2,$p' > ${tmpdir}/snp.stat.txt
cat ${indir}/08_Structure/SNP/result.stat.txt| sed -n '/Indel/,/^$/p'|sed '$d'|sed -n '2,$p' > ${tmpdir}/indel.stat.txt
cat ${indir}/08_Structure/SNP/result.stat.txt| sed -n '/Genetype/,$p' > ${tmpdir}/variantionStat.xls

cp ${indir}/08_Structure/SNP/snp.xls  $outdir/8_variantions/8.1_SNP
cp ${indir}/08_Structure/SNP/indel.xls  $outdir/8_variantions/8.2_InDel

for i in `less  ${indir}/config/mRNA_group.txt |cut -f2|xargs`;do less ${indir}/08_Structure/SNP/${i}.mutation.stat|awk '{FS=OFS="\t"}{for(i=1;i<=NF;i=i+1){a[NR,i]=$i}}END{for(j=1;j<=NF;j++){str=a[1,j];for(i=2;i<=NR;i++){str=str"\t"a[i,j]}print str}}' |head -2 |sed 's/Type/Sample/'|sed "s/Count/${i}/" > ${tmpdir}/${i}.mutation.rev_stat;done
cat ${tmpdir}//*.mutation.rev_stat|sed  '1p;/Sample/d' >${tmpdir}/Mutation.stat
