# Tools
Rscript='Rscript'
vcftools='vcftools'
bin=$(dirname $0)

if [ $# -lt 2 ]
then
    echo "[error] 命令行必须输入 2 个文件：vcf文件 和 展示TajimaD值的染色体ID列表；可选项为分群文件pop_map"
    echo "[e.g.] sh TajimaD.sh ./5_SNP/Total.final_snps.vcf ./0_Reference/chr.list"
    echo "[e.g.] sh TajimaD.sh ./5_SNP/Total.final_snps.vcf ./0_Reference/chr.list pop_map"
    exit 0
fi

vcf=$1
chrlist=$2
pop=$3

# check infile
if [ ! -e ${vcf} ]
then
    echo "[error] Check vcf file. ${vcf} doesn't exist."
    exit 0
fi
vcf=$(readlink -f ${vcf})

if [ ! -e ${chrlist} ]
then
    echo "[error] Check chr list file. ${chrlist} doesn't exist."
    exit 0
fi
chrlist=$(readlink -f ${chrlist})

if [ ${pop} ]
then
  if [ ! -e ${pop} ]
  then
    echo "[error] Check pop file. ${pop} doesn't exist."
    exit 0
  else
    pop=$(readlink -f ${pop})
  fi
fi

# basic setting
window_size=100000

suffix=$(echo $vcf|awk 'BEGIN{FS="."}{print $NF}')
if [ ${pop} ]
then
  # calculate
  pop_list=$(cut -f2 ${pop}|sort -u)
  for temp in ${pop_list};
  do
    awk -v temp="${temp}" '{if($2==temp){print $1}}' ${pop} > ${temp};
    if [ ${suffix} == 'gz' ]
    then
      out_file_name=$(basename $(basename $vcf .gz) .vcf);
      ${vcftools} --gzvcf ${vcf} --out ${temp} --keep ${temp} --recode;
    else
      out_file_name=$(basename $vcf .vcf);
      ${vcftools} --vcf ${vcf} --out ${temp} --keep ${temp} --recode;
    fi
    ${vcftools} --vcf ${temp}.recode.vcf --TajimaD ${window_size} --out ${out_file_name}.${temp}
    
    sed '1d' ${out_file_name}.${temp}.Tajima.D |awk -v temp="${temp}" '{print $0"\t"temp}'>> ${out_file_name}.Tajima.D
  done
  # plot
  awk 'NR==FNR{list[$1]=1}NR>FNR{if($1 in list){print}}' ${chrlist} ${out_file_name}.Tajima.D |sed "1iCHROM\tBIN_START\tN_SNPS\tTajimaD\tPOP"> Chr.${out_file_name}.Tajima.D
  ${Rscript} ${bin}/TajimaD.R Chr.${out_file_name}.Tajima.D TRUE
else
  # calculate
  if [ ${suffix} == 'gz' ]
  then
    out_file_name=$(basename $(basename $vcf .gz) .vcf);
    ${vcftools} --gzvcf ${vcf} --TajimaD ${window_size} --out ${out_file_name};
  else
    out_file_name=$(basename $vcf .vcf);
    ${vcftools} --vcf ${vcf} --TajimaD ${window_size} --out ${out_file_name};
  fi
  # plot
  awk 'NR==FNR{list[$1]=1}NR>FNR{if($1 in list){print}}' ${chrlist} ${out_file_name}.Tajima.D |sed "1iCHROM\tBIN_START\tN_SNPS\tTajimaD"> Chr.${out_file_name}.Tajima.D
  ${Rscript} ${bin}/TajimaD.R Chr.${out_file_name}.Tajima.D
fi




# 交付结果
# 分为两种情况

# 如果没有分群信息：
# 16_TajimaD/Total.final_snps.Tajima.D
# 16_TajimaD/TajimaD.png
# 16_TajimaD/TajimaD.pdf

# 如果有分群信息：
# 16_TajimaD/Total.final_snps.pop1.Tajima.D
# 16_TajimaD/Total.final_snps.pop2.Tajima.D
# ...
# 16_TajimaD/TajimaD.png
# 16_TajimaD/TajimaD.pdf
