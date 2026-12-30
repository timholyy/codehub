#!/bin/bash

#set -e

while getopts "s:n" opt;do
	case $opt in
		s)
			species=$OPTARG				
			;;
		n)
			noenrich=1
			;;
		\?)
			echo "Invalid option: -$OPTARG"
			;;
	esac
done	


program_path=`dirname $0`

### Check all file ###

ori_path=`pwd`
for folder in `ls -d */ | grep -P '_vs_|_'`
do
	KEGG_path=$ori_path/${folder}KEGG/
	echo $KEGG_path
	cd $KEGG_path
	#diff_list= $KEGG_path/diff.txt
	#diff_list= diff.txt
	if [ -e diff.txt ];then
	   echo "3------"
		dos2unix diff.txt
	fi
done

	if [ -e META_up.txt ] && [ -e META_down.txt ] && [ -e info-diff.txt ];then
	  echo "1---------"
		dos2unix META_up.txt META_down.txt info-diff.txt
	else
	   echo "2----------"
		dos2unix info-Q350.txt
	fi
cd $ori_path
if [ ! $noenrich ]
then
   echo "4-----------"
	Rscript $program_path/kegg_batch_meta_v2.R $ori_path $species 1 
else
   echo "5-----------"
	Rscript $program_path/kegg_batch_meta_v2.R $ori_path $species 0
fi
