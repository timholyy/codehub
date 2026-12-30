#!/bin/bash
vcf=$1
pop_map=$2
# vcf转格式，生成了PopA.map和PopA.ped两个文件
/PERSONALBIO/work/genome/g00/software/local/bin/vcftools --vcf ${vcf} --plink --out PopA
# 用plink转成二进制文件，生成了分别以bed bim fam为后缀的PopA文件 
#/PERSONALBIO/work/genome/g00/software/local/bin/plink --noweb --file PopA --make-bed --out PopA_bfile 
# 用gcta做主成分分析
/PERSONALBIO/work/genome/g00/software/local/bin/plink --file PopA --make-bed --out PopA_bfile --pca --make-grm-bin
#/PERSONALBIO/work/genome/g00/software/biosoftware/gcta64/gcta-1.94.1-linux-kernel-3-x86_64/gcta-1.94.1 --bfile PopA_bfile --maf 0.05 --make-grm --out PopA_grm --thread-num 16
#/PERSONALBIO/work/genome/g00/software/biosoftware/gcta64/gcta-1.94.1-linux-kernel-3-x86_64/gcta-1.94.1 --grm PopA_grm --pca 3 --out PopA_pca
# arrange data
cat ${pop_map} | sort -k1,1 > pop_new
awk '{print $2"\t"$3"\t"$4"\t"$5}' PopA_bfile.eigenvec | sort -k1,1 > PopA_bfile.eigenvec.new
join -j 1 PopA_bfile.eigenvec.new pop_new | awk 'BEGIN{OFS="\t";print "Sample","PC1","PC2","PC3","Population"}{print $1,$2,$3,$4,$5}' > PCA_data.txt
# fig
Rscript /PERSONALBIO/work/genome/g00/Pipeline/GBS/Script/PCA_plot.R PCA_data.txt PopA_bfile.eigenval
