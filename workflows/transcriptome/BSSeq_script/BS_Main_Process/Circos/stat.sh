if [ $# != 4 ] ; then
        echo ""
        echo "USAGE: sh $0 sample Methylation_sort_dir outdir bed_file"
                echo "USAGE: sh $0  /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/BS_Main_Process/Circos/stat.sh E35_0h /Business/psn_company/t10/work/Tnj202204064/TPL202204921/test/03_Methylation/Sorted ./ /Business/psn_company/t10/work/Tnj202204064/TPL202204921/04_Sample_methylation_analysis/circos/genome.sorted.bed"
        echo ""
        exit 1;
fi
sample=$1
Methylation_sort_dir=$2
outdir=$3
bed_file=$4

mkdir -p  ${outdir}/${sample}
#cd ${outdir}/${sample}

if test -e ${outdir}/${sample}/Methylation.plus.Coverage.bed
        then 
        rm -f ${outdir}/${sample}/Methylation.plus.Coverage.bed
        touch ${outdir}/${sample}/Methylation.plus.Coverage.bed
else
	touch ${outdir}/${sample}/Methylation.plus.Coverage.bed
fi

if test -e ${outdir}/${sample}/Methylation.negative.Coverage.bed
        then 
        rm -f ${outdir}/${sample}/Methylation.negative.Coverage.bed
        touch ${outdir}/${sample}/Methylation.negative.Coverage.bed
else
	touch ${outdir}/${sample}/Methylation.negative.Coverage.bed
fi


awk -v outdir=${outdir}/${sample} 'BEGIN{FS=OFS="\t"}$3=="+"&&($4+$5)>0{print $1,$2-1,$2,$6"|"$7,$4,$3,$2-1,$2,$5 >> outdir"/Methylation.plus.Coverage.bed"}$3=="-"&&($4+$5)>0{print $1,$2-1,$2,$6"|"$7,$4,$3,$2-1,$2,$5 >> outdir"/Methylation.negative.Coverage.bed"}'  ${Methylation_sort_dir}/${sample}_sorted.cx.txt


#sort Methylation.negative.Coverage.bed -k1,1 -k2,2n -S 20G -T ./> sort_negative  
#sort Methylation.plus.Coverage.bed -k1,1 -k2,2n -S 20G -T ./ > sort_plus 

bedtools map -a ${bed_file} -b ${outdir}/${sample}/Methylation.negative.Coverage.bed -c 5 >${outdir}/${sample}/negative.Covered.txt
bedtools map -a ${bed_file} -b ${outdir}/${sample}/Methylation.negative.Coverage.bed -c 9 >${outdir}/${sample}/negative.Uncover.txt
bedtools map -a ${bed_file} -b ${outdir}/${sample}/Methylation.plus.Coverage.bed -c 5 >${outdir}/${sample}/plus.Covered.txt
bedtools map -a ${bed_file} -b ${outdir}/${sample}/Methylation.plus.Coverage.bed -c 9 >${outdir}/${sample}/plus.Uncover.txt

#对每一个覆盖度进行计算
awk 'BEGIN{FS=OFS="\t"}FNR==NR{a[FNR]=$0}FNR<NR{split(a[FNR],b,"\t");if($4+b[4]!=0){c=b[4]/($4+b[4])}else{c=0};print $1,$2,$3,c}' ${outdir}/${sample}/negative.Covered.txt ${outdir}/${sample}/negative.Uncover.txt > ${outdir}/${sample}/neg 
awk 'BEGIN{FS=OFS="\t"}FNR==NR{a[FNR]=$0}FNR<NR{split(a[FNR],b,"\t");if($4+b[4]!=0){c=b[4]/($4+b[4])}else{c=0};print $1,$2,$3,c}' ${outdir}/${sample}/plus.Covered.txt ${outdir}/${sample}/plus.Uncover.txt > ${outdir}/${sample}/pos 

#最后进合并
awk 'BEGIN{FS=OFS="\t"}FNR==NR{a[FNR]=$4}FNR<NR{print $0","a[FNR]}' ${outdir}/${sample}/pos ${outdir}/${sample}/neg> ${outdir}/${sample}/1D.Methyl.stranded.Cov.txt 

