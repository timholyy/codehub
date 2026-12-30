if [ $# != 5 ] ; then
        echo ""
        echo "USAGE: sh $0 F5_B10_1.cx.txt /Business/psn_company/t01/public/Database/genome/Oryza_sativa_104/GTF/mRNA.bed F5_B10_1 ./ mRNA"
        echo ""
        exit 1;
fi

cx=$1
bed=$2
prefix=$3
outdir=$4
area=$5

bedtools intersect -a ${cx} -b ${bed} -wb  |awk 'BEGIN{FS=OFS="\t"}{if($1"\t"$2"\t"$3 != sum && $4 == $14){sum=$1"\t"$2"\t"$3;print $0}}' > ${outdir}/${prefix}_${area}.bed
