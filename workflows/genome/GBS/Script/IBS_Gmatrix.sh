if [ $# -ne 1 ]
then
    echo "[error] 命令行需要输入vcf文件"
    echo "[e.g.] sh IBS_Gmatrix.sh ./5_SNP/Total.final_snps.vcf"
    exit 0
fi

vcf=$1
if [ ! -e ${vcf} ]
then
    echo "[error] Check vcf file. ${vcf} doesn't exist."
    exit 0
fi
vcf=`readlink -f ${vcf}`
# 格式转换

mkdir 13_IBS;cd 13_IBS;
/PERSONALBIO/Publicsoftware/miniconda2/bin/vcftools --vcf ${vcf} --plink --out filter

# IBS
/PERSONALBIO/Publicsoftware/miniconda2/bin/plink --file filter --cluster --distance ibs flat-missing square
~G03/.conda/envs/R36/bin/Rscript /PERSONALBIO/Work/Genome/G03/soft/G-matrix/Ver2/heatmap_ibs.R plink.mibs plink.mibs.id

# Gmatrix
cd ..;
mkdir 14_Gmatrix;cd 14_Gmatrix;
ln -s ../13_IBS/filter.* ./;
/PERSONALBIO/Publicsoftware/miniconda2/bin/plink --file filter --recode 12 --out filter.12 --threads 4
cat filter.12.ped | cut -d" " -f2,7- | awk '{$1=NR; print}' > marker.dat
ln -s filter.12.map map.dat
cp /PERSONALBIO/Work/Genome/G03/soft/G-matrix/Ver2/par.dat ./
/PERSONALBIO/Work/Genome/G03/soft/G-matrix/Ver2/gmatrix par.dat > g.output
cut -d" " -f 1 filter.12.ped > sample.list
~G03/.conda/envs/R36/bin/Rscript /PERSONALBIO/Work/Genome/G03/soft/G-matrix/Ver2/heatmap_g.R pop.gmat sample.list

