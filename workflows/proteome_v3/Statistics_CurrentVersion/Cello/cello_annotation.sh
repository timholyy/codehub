#!/bin/bash

#set -e

while getopts "o:" opt;do
	case $opt in
		o)
			cello_species=$OPTARG
			;;
		\?)
			echo "Invalid option: -$OPTARG"
			;;
	esac
done

program_path=`dirname $0`

input_file=all.fasta

#if [ -e cello_result.txt ];then
#	rm cello_result.txt
#fi

if [[ ${cello_species} =~ "_" ]]
then
	my_species=${cello_species:3}
	cello_species="eu"
fi


if [ ! -e $input_file ];then
	echo "$input_file is not exit! Please input $input_file!"
	exit 1
else 
	if [ ! -e cello_result.txt ];then
		dos2unix $input_file
		python3 $program_path/cello.py ./ $cello_species
		perl $program_path/protein2Loc.pl ./
		if [ $my_species ];then
			if [ ${my_species} == "m" ];then
				echo "hello"
				python3 $program_path/del_Cytoplasmic.py ./
			fi
		fi
	fi
fi
echo "$Cello result has been already completed!"
proteinLoc=protein2Loc.txt

ori_path=`pwd`
for folder in `ls -d */`
do
	diff_list=$ori_path/${folder}diff_list.txt
	if [ -e $diff_list ];then
		dos2unix $diff_list
		mkdir $ori_path/${folder}cello
		Rscript $program_path/extract_loc.R $proteinLoc $diff_list $ori_path/${folder}cello/protein2Loc.txt 2>/dev/null
		perl $program_path/Loc2proteins.pl $ori_path/${folder}cello/ 2>/dev/null
	fi
done

Rscript $program_path/SubLocPie.R ./
