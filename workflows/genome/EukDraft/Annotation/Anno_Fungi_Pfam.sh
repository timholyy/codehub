protein=$1
Pfam_DB="/PERSONALBIO/work/genome/g01/database/BacCompleteGenome/pfam/pfam_20230220/pfam_A_full"
/PERSONALBIO/work/genome/g00/software/local/bin/mmseqs createdb $protein query_db
/PERSONALBIO/work/genome/g00/software/local/bin/mmseqs search query_db $Pfam_DB result tmp -k 5 -s 7
/PERSONALBIO/work/genome/g00/software/local/bin/mmseqs convertalis query_db $Pfam_DB result result.m8
sed "1iquery_identifiers\ttarget_identifiers\tsequence_identity\talignment_length\tmismatches_num\tgap_openings_num\tquery_domain_start\tquery_domain_end\ttarget_domain_start\ttarget_domain_end\tE-value\tbit_score" result.m8 > pfam.xls
awk 'NR>1{print $1}' pfam.xls |sort |uniq |wc -l > pfam_number
rm -rf result* query_db* tmp
