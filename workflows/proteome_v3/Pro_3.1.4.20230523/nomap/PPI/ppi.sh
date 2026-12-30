#!/bin/bash

#set -e

program_path=`dirname $0`
ori_path=`pwd`

for i in `ls -d */ `
do
ppi_dir=$i/ppi
if [ -e $ppi_dir ];then
	cd $ppi_dir
	perl $program_path/extract_p2p_list.pl ./
	#cp ../1.txt 11.txt
	#awk 'NR>1' 11.txt>111.txt
	#awk 'BEGIN{FS=OFS="\t"}{if($3 >= 1){print $1}}' 111.txt >up_list.txt
	#awk 'BEGIN{FS=OFS="\t"}{if($3 < 1){print $1}}' 111.txt >down_list.txt
	#perl /database/proteome/code_Version1/PPI/extract_updownp2p.pl p2p_list.txt up_list.txt p2p_list_up.txt
	#perl /database/proteome/code_Version1/PPI/extract_updownp2p.pl p2p_list.txt down_list.txt p2p_list_down.txt
	echo $i
	Rscript $program_path/ppi.R $ori_path/$i
	#rm 11.txt 111.txt p2p_list_up.txt p2p_list_down.txt up_list.txt down_list.txt
	cd -
fi
done
