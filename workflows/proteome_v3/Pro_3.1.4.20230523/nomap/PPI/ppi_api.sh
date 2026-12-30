#!/bin/bash

#set -e

while getopts "s:n:b" opt;do
	case $opt in
		s)
			species=$OPTARG				
			;;
		n)
			common=1
			;;
		b)
			blast=1
			;;
		\?)
			echo "Invalid option: -$OPTARG"
			;;
	esac
done

echo "-s $species -b $blast" > command1.txt

if [ ! $blast ];then
	input_file=all_list.txt
else
	input_file=all.fasta
fi


if [ -e $input_file ]
then
	echo "Begin to use $input_file to PPI mapping"
else
	echo "Cannot find $input_file file in `pwd`"
	exit 1
fi

dos2unix $input_file

program_path=`dirname $0`
ori_path=`pwd`
tsv_file=string_interactions.tsv
p2p_file=p2p_list.txt

blastdb=/database/PPIdb/$species/protein.sequences.v11.0.fa

if [ ! -e $tsv_file ] || [ ! -e $p2p_file ];then
	if [ ! $blast ];then
		if [ ! -e /database/PPIdb/$species ];then
			mkdir /database/PPIdb/$species
		fi
		if [ ! -e /database/PPIdb/$species/protein.aliases.v11.0.txt ];then
			grep -i "^$species\." /database/PPIdb/protein.aliases.v11.0.txt >/database/PPIdb/$species/protein.aliases.v11.0.txt
			grep -i "^$species\." /database/PPIdb/protein.links.detailed.v11.0.txt >/database/PPIdb/$species/protein.links.detailed.v11.0.txt
			grep -i "^$species\." /database/PPIdb/protein.info.v11.0.txt >/database/PPIdb/$species/protein.info.v11.0.txt
		fi
		python3 $program_path/extract_ppi.py ./ $species 0
	else
		if [ ! -e /database/PPIdb/$species ];then
			mkdir /database/PPIdb/$species
		fi
		if [ ! -e /database/PPIdb/$species/protein.aliases.v11.0.txt ];then
			grep -i "^$species\." /database/PPIdb/protein.aliases.v11.0.txt >/database/PPIdb/$species/protein.aliases.v11.0.txt
			grep -i "^$species\." /database/PPIdb/protein.links.detailed.v11.0.txt >/database/PPIdb/$species/protein.links.detailed.v11.0.txt
			grep -i "^$species\." /database/PPIdb/protein.info.v11.0.txt >/database/PPIdb/$species/protein.info.v11.0.txt
		fi
		if [ ! -e $blastdb ];then
			python3 $program_path/extract_peps.py /database/PPIdb/$species /database/PPIdb/species.v11.0.txt $species /database/PPIdb/protein.sequences.v11.0.fa
			/usr/local/biosoft/blast+/ncbi-blast-2.8.0+/bin/makeblastdb -in /database/PPIdb/$species/protein.sequences.v11.0.fa -parse_seqids -dbtype prot -title protein.sequences.v11.0.fa -out /database/PPIdb/$species/protein.sequences.v11.0.fa
		fi
		blastp -query $input_file -db /database/PPIdb/$species/protein.sequences.v11.0.fa -evalue 1e-5 -out blast_ppi -outfmt 6 -num_alignments 1 -max_hsps 1 -num_threads 15
		python3 $program_path/extract_ppi.py ./ $species 1
	fi
fi

for i in `ls -d */ `
do
difflist=$i/diff_list.txt
if [ -e $difflist ];then
	ppi_dir=$i/ppi
	if [ ! -e $ppi_dir ];then
		mkdir $ppi_dir
	fi
	cd $i
	python3 $program_path/extract_dif_ppi.py ./ $ori_path/p2p_list.txt $ori_path/string_interactions.tsv
	echo $i
        Rscript $program_path/ppi_api.R $ori_path/$i
	cd -
fi
done

cd /
