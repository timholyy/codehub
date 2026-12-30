kmer=$1
xls=$2
awk '{print NR,$1}' $xls >$kmer.xls
perl /mnt/ilustre/users/yao.hu/software/survey/bin/stat4krst_v1.1.pl -k $kmer $kmer.xls ./
