perl_dir=/PERSONALBIO/Publicsoftware/miniconda2/bin
R_dir=/PERSONALBIO/Publicsoftware/R/R-3.4.4/bin
python_dir=/PERSONALBIO/Publicsoftware/python/python2.7.9/bin
export PATH=${script_dir}:${python_dir}:${R_dir}:${perl_dir}:$PATH
export PERL5LIB="/PERSONALBIO/Publicsoftware/perl5/lib/perl5"
export PERL_LOCAL_LIB_ROOT="/PERSONALBIO/Publicsoftware/perl5"

script_dir=$(dirname $(readlink -f "$0"))"/after.call"


# Indel类型统计、突变频谱等
mkdir stat_result
# InDel homo. heter. stat
grep -v '#' Total.final_indels.vcf|awk -F "\t" '{print $10}'|awk -F ":" '{print $1}'|sort|uniq -c > ./stat_result/homo_heter_IndDel_stat
grep -v '#' Total.final_indels.vcf|wc -l >> ./stat_result/homo_heter_IndDel_stat
echo "Generic InDels:" >> ./stat_result/homo_heter_IndDel_stat
echo "Insertion:" >> ./stat_result/homo_heter_IndDel_stat
grep -v "#" Total.final_indels.vcf |grep -v "1/2"|awk -F "\t" 'length($4)<length($5)'|wc -l >> ./stat_result/homo_heter_IndDel_stat
echo "Deletion:" >> ./stat_result/homo_heter_IndDel_stat
grep -v "#" Total.final_indels.vcf |grep -v "1/2"|awk -F "\t" 'length($4)>length($5)'|wc -l >> ./stat_result/homo_heter_IndDel_stat
grep "1/2" Total.final_indels.vcf|awk -F "\t" '{print $4"\t"$5}'|cut -d ',' -f 1 > ./stat_result/temp_insert_12_1
grep "1/2" Total.final_indels.vcf|awk -F "\t" '{print $4"\t"$5}' > ./stat_result/temp_insert_12_2
sed -ir 's/\t.*,/\t/g' ./stat_result/temp_insert_12_2
cat ./stat_result/temp_insert_12_1 ./stat_result/temp_insert_12_2 > ./stat_result/temp_insert_12
rm ./stat_result/temp_insert_12_*
echo "Compound InDels:" >> ./stat_result/Total.IndDel_stat
echo "Insertion:" >> ./stat_result/Total.IndDel_stat
awk 'length($1)<length($2)' ./stat_result/temp_insert_12|wc -l >> ./stat_result/Total.IndDel_stat
echo "Deletion:" >> ./stat_result/Total.IndDel_stat
awk 'length($1)>length($2)' ./stat_result/temp_insert_12|wc -l >> ./stat_result/Total.IndDel_stat
# InDels length stat(except 1/2)
grep -v "#" Total.final_indels.vcf|grep -v "1/2"|awk -F "\t" '{print $4"\t"$5}'> ./stat_result/temp_insert_non_12
cat ./stat_result/temp_insert_12 ./stat_result/temp_insert_non_12 > ./stat_result/temp_insert
# insert length=1
awk 'length($1)==length($2)' ./stat_result/temp_insert|awk -F "\t" '{print $1}' > ./stat_result/InDels_length_stat_tmp1
awk '{print $1"\t"length($1)}' ./stat_result/InDels_length_stat_tmp1 > ./stat_result/InDels_length_stat_1
# insert length!=1 and deletion
awk 'length($1)>length($2)' ./stat_result/temp_insert|awk -F "\t" '{print $1}' > ./stat_result/InDels_length_stat_tmp2
awk '{print $1"\t"(-1)*length($1)}' ./stat_result/InDels_length_stat_tmp2 > ./stat_result/InDels_length_stat_2
# insert length!=1 and insertion
awk 'length($1)<length($2)' ./stat_result/temp_insert|awk -F "\t" '{print $2}' > ./stat_result/InDels_length_stat_tmp3
awk '{print $1"\t"length($1)}' ./stat_result/InDels_length_stat_tmp3 > ./stat_result/InDels_length_stat_3
# Total
cat ./stat_result/InDels_length_stat_1 ./stat_result/InDels_length_stat_2 ./stat_result/InDels_length_stat_3 > ./stat_result/InDels_length_stat

cd ./stat_result
Rscript ${script_dir}/InDel_Length.R InDels_length_stat Total
cd ..
