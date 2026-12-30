#!/bin/bash

#set -e

while getopts "s:t:n:" opt;do
	case $opt in
		s)
			species=$OPTARG				
			;;
                t)
                        type_species=$OPTARG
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
for folder in `ls -d */`
do
	diff_list=$ori_path/${folder}diff_list.txt
	if [ -e $diff_list ];then
		dos2unix $diff_list
	fi
done

if [[ ${species} =~ "_" ]]
then
	species_type="ko"
else
	species_type=${species}
fi

if [ ! -e ${species_type}.pathway ]
then
	Rscript $program_path/download_inf_pathway.R $species_type ./ #2>/dev/null
fi
all_list=all_list.txt
input_file=all.fasta
species_list=("Archaea" "Bacteria" "Birds" "Fish" "Fungi" "Insects" "Mammal" "Plant")

if [ ${species:0:2} == ko ]
then
	if [ ! -e $all_list ] && [ ! -e all.ko -a ! -e $input_file ]
	then
		echo "Cannot find $all_list or all.ko file in `pwd`"
		exit 1
	fi
	
	if [ -e all.ko ]
	then
		dos2unix $all_list all.ko
	else
		dos2unix $all_list $input_file
		my_species=${species:3}
		if [[ ${species_list[@]} =~ ${my_species} ]]
		then
			python2 /database/kobas/kobas-3.0/scripts/annotate.py -i $input_file -t fasta:pro -s ko -e 1e-3 -c 0.5 -k /database/kobas/kobas-3.0/ -y /database/KEGGdb/KO/${my_species} -q /database/kobas/kobas-3.0/sqlite3/ -n 20 -o kobas_result
		else
			if [ ! -e $my_species.list ]
			then
				echo $my_species >$my_species.list
			fi
			mkdir $my_species
			python /database/KEGGdb/KO/extract_seqs.py ./$my_species $my_species.list /database/kobas/kobas-3.0/seq_pep/ko.pep.fasta
			cd $my_species && /usr/local/biosoft/blast+/ncbi-blast-2.8.0+/bin/makeblastdb -in ko.pep.fasta -dbtype prot -title ko.pep.fasta -out ko.pep.fasta
			cd ..
			python2 /database/kobas/kobas-3.0/scripts/annotate.py -i $input_file -t fasta:pro -s ko -e 1e-3 -c 0.5 -k /database/kobas/kobas-3.0/ -y ./$my_species -q /database/kobas/kobas-3.0/sqlite3/ -n 20 -o kobas_result
			rm -r ./$my_species
		fi
		python $program_path/pro2ko.py ./
	fi
else
	if [ ! -e $all_list ]
	then
		echo "Cannot find $all_list file in `pwd`"
		exit 1
	fi

	if [ -e all.ko ];then
		dos2unix all.ko
	else
		Rscript $program_path/extract_keggid.R ./ $all_list $species_type #2>/dev/null
		dos2unix all.ko
	fi

fi
echo "kegg_done_before_batche"

if [ ! $noenrich ]
then
	Rscript $program_path/kegg_batch.R ./ $species_type 1 $type_species #2>/dev/null
else
	Rscript $program_path/kegg_batch.R ./ $species_type 0 $type_species #2>/dev/null
fi
