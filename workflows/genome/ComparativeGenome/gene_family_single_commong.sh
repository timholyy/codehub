cat list |while read sample
do 
#sample=$1
mkdir ${sample}
cd ${sample}
cp ../1_geneFamily/ortho2species.xls . 
all_num=`head -1 ortho2species.xls |awk '{print NF-1}'`
echo -e "样本数:$all_num"
num=`head -1 ortho2species.xls|xargs -n 1 |awk -va=${sample} '{if($1 == a){print NR}}'`

echo -e "目标序列位置：$num"
#共有
cat ortho2species.xls |grep "${all_num} taxa" |cut -f $num |sed "s/;/\n/g" |sort -u |sed "/^$/d" >${sample}.commond.id
#特有
for ((i=1;i<=${all_num}+1;i++)) 
do 
if (( $i == 1 ));then
    m=$(($i+1))
    cp ortho2species.xls ${m}.txt
elif (($i != $num));then
    m=$(($i+1))
    awk -va=$i 'BEGIN{FS="\t";OFS="\t"}{if($a == ""){print $0} }' ${i}.txt >${m}.txt
elif (($i == $num));then
    m=$(($i+1))
    awk -va=$i 'BEGIN{FS="\t";OFS="\t"}{if($a != ""){print $0} }' ${i}.txt >${m}.txt
else
    echo ${i}
fi
echo -e "i=${i}"
echo -e "m=${m}"
done
cat ${m}.txt | cut -f ${num} | sed "s/;/\n/g"|sort -u|sed "/^$/d" >${sample}.single.id
rm *txt

#提取毒力基因 ，根据id提取最终结果
perl /PERSONALBIO/work/genome/g10/jiangjj/project/BacCompleteGenome/src/list2fasta_ref.pl  ${sample}.commond.id ../1_geneFamily/${sample}.faa ${sample}.commond.faa

perl /PERSONALBIO/work/genome/g10/jiangjj/project/BacCompleteGenome/src/list2fasta_ref.pl ${sample}.single.id  ../1_geneFamily/${sample}.faa ${sample}.single.faa

#perl /PERSONALBIO/Work/Mg/Mg02/bin/list2fasta_ref.pl  ${sample}.commond.id ../Faa/${sample}.faa ${sample}.commond.faa
#perl /PERSONALBIO/Work/Mg/Mg02/bin/list2fasta_ref.pl ${sample}.single.id  ../Faa/${sample}.faa ${sample}.single.faa
#cat ../../${sample}/annotation/*/5_SubSystem/3_VFDB/*.STD |cut -f 1 |sed "/^orf_id$/d"| sed "/^$/d"|sort -u >${sample}.vfdb.id

#perl /PERSONALBIO/Work/Mg/Mg02/bin/list2fasta_ref.pl  ${sample}.vfdb.id ${sample}.commond.faa  ${sample}.commond.vfdb.faa
#perl /PERSONALBIO/Work/Mg/Mg02/bin/list2fasta_ref.pl  ${sample}.vfdb.id ${sample}.single.faa ${sample}.single.vfdb.faa
cd ../

done
