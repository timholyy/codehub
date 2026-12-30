diamond blastx -q $1 -d $2 -e 0.00001 -f 6 -p 20 --more-sensitive -o $4/blast_out --max-target-seqs 1
perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T04/wlp_development/Network/release02/blastx2PPI.pl $4/blast_out $3 $4/PPI.txt
