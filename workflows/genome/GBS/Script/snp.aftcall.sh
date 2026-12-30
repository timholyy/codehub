perl_dir=/PERSONALBIO/Publicsoftware/miniconda2/bin
R_dir=/PERSONALBIO/Publicsoftware/R/R-3.4.4/bin
python_dir=/PERSONALBIO/Publicsoftware/python/python2.7.9/bin
export PATH=${python_dir}:${R_dir}:${perl_dir}:$PATH
export PERL5LIB="/PERSONALBIO/Publicsoftware/perl5/lib/perl5"
export PERL_LOCAL_LIB_ROOT="/PERSONALBIO/Publicsoftware/perl5"

script_dir=$(dirname $(readlink -f "$0"))"/after.call"
ref=../0_Reference/Genome.fasta


# SNP类型统计、突变频谱等
mkdir stat_result
# SNP homo. heter. stat
grep -v '#' Total.final_snps.vcf|awk -F "\t" '{print $10}'|awk -F ":" '{print $1}'|sort|uniq -c > ./stat_result/Total.SNP_stat
grep -v '#' Total.final_snps.vcf|wc -l >> ./stat_result/Total.SNP_stat
# SNP type frequency (A/T/G/C>A/T/G/C)
grep -v "#" Total.final_snps.vcf|awk -F "\t" '{print $4">"$5}'|sort > ./stat_result/frequency_SNP_stat
grep ',' ./stat_result/frequency_SNP_stat > ./stat_result/frequency_SNP_stat_tmp1
cut -d "," -f 1 ./stat_result/frequency_SNP_stat_tmp1 > ./stat_result/frequency_SNP_stat_tmp1_1
sed 's/>.,/>/g' ./stat_result/frequency_SNP_stat_tmp1 > ./stat_result/frequency_SNP_stat_tmp1_2
cat ./stat_result/frequency_SNP_stat_tmp1_1 ./stat_result/frequency_SNP_stat_tmp1_2 > ./stat_result/frequency_SNP_stat_tmp1
grep -v ',' ./stat_result/frequency_SNP_stat > ./stat_result/frequency_SNP_stat_tmp2

cd stat_result
sed -i 's/^A>C/T:A>G:C/g' frequency_SNP_stat_tmp1
sed -i 's/^A>G/T:A>C:G/g' frequency_SNP_stat_tmp1
sed -i 's/^A>T/T:A>A:T/g' frequency_SNP_stat_tmp1
sed -i 's/^C>A/C:G>A:T/g' frequency_SNP_stat_tmp1
sed -i 's/^C>G/C:G>G:C/g' frequency_SNP_stat_tmp1
sed -i 's/^C>T/C:G>T:A/g' frequency_SNP_stat_tmp1
sed -i 's/^G>A/C:G>T:A/g' frequency_SNP_stat_tmp1
sed -i 's/^G>C/C:G>G:C/g' frequency_SNP_stat_tmp1
sed -i 's/^G>T/C:G>A:T/g' frequency_SNP_stat_tmp1
sed -i 's/^T>A/T:A>A:T/g' frequency_SNP_stat_tmp1
sed -i 's/^T>C/T:A>C:G/g' frequency_SNP_stat_tmp1
sed -i 's/^T>G/T:A>G:C/g' frequency_SNP_stat_tmp1
sort frequency_SNP_stat_tmp1 |uniq -c|sed -r 's/^\s+//' > frequency_SNP_Compound
sed -i 's/^A>C/T:A>G:C/g' frequency_SNP_stat_tmp2
sed -i 's/^A>G/T:A>C:G/g' frequency_SNP_stat_tmp2
sed -i 's/^A>T/T:A>A:T/g' frequency_SNP_stat_tmp2
sed -i 's/^C>A/C:G>A:T/g' frequency_SNP_stat_tmp2
sed -i 's/^C>G/C:G>G:C/g' frequency_SNP_stat_tmp2
sed -i 's/^C>T/C:G>T:A/g' frequency_SNP_stat_tmp2
sed -i 's/^G>A/C:G>T:A/g' frequency_SNP_stat_tmp2
sed -i 's/^G>C/C:G>G:C/g' frequency_SNP_stat_tmp2
sed -i 's/^G>T/C:G>A:T/g' frequency_SNP_stat_tmp2
sed -i 's/^T>A/T:A>A:T/g' frequency_SNP_stat_tmp2
sed -i 's/^T>C/T:A>C:G/g' frequency_SNP_stat_tmp2
sed -i 's/^T>G/T:A>G:C/g' frequency_SNP_stat_tmp2
sort frequency_SNP_stat_tmp2 |uniq -c|sed -r 's/^\s+//' > frequency_SNP_Generic
cat frequency_SNP_stat_tmp1 frequency_SNP_stat_tmp2 > frequency_SNP_stat_tmp
sort frequency_SNP_stat_tmp |uniq -c|sed -r 's/^\s+//' > frequency_SNP_total
cat frequency_SNP_total  frequency_SNP_Generic frequency_SNP_Compound > stat_frequency_SNP
# SNP frequency plot
Rscript ${script_dir}/SNP_freq_plot.R frequency_SNP_stat_tmp
cd ..


# SNP before_after position preference
# temp file
grep -v "#" Total.final_snps.vcf|awk -F "\t" 'length($5)==1 {print $1"\t"$2"\t"$3"\t"$4"\t"$5}' > ./stat_result/SNP_positon_prefer_tmp
# mutation position in chromosome
awk '{print $1"\t"$2}' ./stat_result/SNP_positon_prefer_tmp > ./stat_result/SNP_ID_tmp
perl ${script_dir}/Five_snp_filter.pl -i ./stat_result/SNP_ID_tmp -r ${ref} -o ./stat_result/SNP_ID_tmp.filter
# get sequence of 5 bases upstream and downstream in ref
python ${script_dir}/Sequence_Choose.py ${ref} ./stat_result/SNP_ID_tmp.filter ./stat_result/SNP.fasta
# remove sequence id
grep -v ">" ./stat_result/SNP.fasta > ./stat_result/SNP_Sequence
# make columns
python ${script_dir}/Sequence_col.py ./stat_result/SNP_Sequence ./stat_result/SNP_Sequence_Table
# mutation base
# debug: Error in scan(file = file, what = what, sep = sep, quote = quote, dec = dec,  :
#awk '{print $5}' ./stat_result/SNP_positon_prefer_tmp > ./stat_result/SNP_Alt_tmp
grep -F -f ./stat_result/SNP_ID_tmp.filter ./stat_result/SNP_positon_prefer_tmp | cut -f5 > ./stat_result/SNP_Alt_tmp
# final columns
paste ./stat_result/SNP_Sequence_Table ./stat_result/SNP_Alt_tmp  --delimiters=""|awk '{print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$12"\t"$7"\t"$8"\t"$9"\t"$10"\t"$11}' > ./stat_result/SNP_Sequence_final_for_plot

cd ./stat_result
# unify format
sed -i 's/a/A/g' SNP_Sequence_final_for_plot
sed -i 's/g/G/g' SNP_Sequence_final_for_plot
sed -i 's/c/C/g' SNP_Sequence_final_for_plot
sed -i 's/t/T/g' SNP_Sequence_final_for_plot
Rscript ${script_dir}/SNP_position_pref.R SNP_Sequence_final_for_plot
cd ..
