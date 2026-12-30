python /PERSONALBIO/work/genome/g00/Pipeline/GBS/Script/poplist.py ../pop_map
cut -f 2 ../pop_map|uniq|awk '{print $1".LDdecay.stat.gz\t"$1}' > allLDdecay.list
cut -f 2 ../pop_map|uniq|xargs -i /PERSONALBIO/work/genome/g00/software/local/bin/PopLDdecay -InVCF ../5_SNP/Total.final_snps.vcf  -OutStat {}.LDdecay -MaxDist 1000 -SubPop ../split/{}.list;
perl /PERSONALBIO/work/genome/g00/software/biosoftware/PopLDdecay/PopLDdecay-3.42/bin/Plot_MultiPop.pl  -inList  ../split/allLDdecay.list  -output LD -bin1 50 -bin2 1000 -break 200;
