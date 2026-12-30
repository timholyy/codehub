#!/bin/bash




while getopts "d:e:" opt;do
	case $opt in
		d)
			db_path=$OPTARG
			;;
		e)
			e_path=$OPTARG
			;;
	esac
done	


psiblast -db /database/blastdb/swiss-prot/uniprot_sprot/swissprot -query $db_path -num_iterations 3 -out_ascii_pssm $e_path
