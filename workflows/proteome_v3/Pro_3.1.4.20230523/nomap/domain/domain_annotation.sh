#!/bin/bash

#set -e

program_path=`dirname $0`

input_file=all_list.txt
input_fasta=all.fasta

dos2unix $input_file $input_fasta

domain_result=domain_result

if [ -e $domain_result ]
then
	echo "$domain_result has been already completed!"
	dos2unix $domain_result 2>/dev/null
else
	bash /database/interproscan/interproscan-5.25-64.0/interproscan.sh -appl pfam -i $input_fasta -o $domain_result -f TSV
	rm -rf temp
fi

echo "Begin to Enrichment !!!"

Rscript $program_path/Domain.R ./ #2>/dev/null
