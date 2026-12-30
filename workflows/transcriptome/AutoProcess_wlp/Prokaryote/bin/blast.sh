query=$1
echo "bsub -q VIP_p -R \"affinity[thread(16)]\" -e $query.nr.e -o $query.nr.o blastx -query $query -db /YZGROUP/personalbio/transcriptome/work/wanglp/Database/NR/Bac -out blast.nr.xml -outfmt 5 -evalue 1e-5 -num_threads 16 -max_target_seqs 5"
echo "bsub -q VIP_p -R \"affinity[thread(16)]\" -e $query.egg.e -o $query.egg.o blastx -query $query -db /YZGROUP/personalbio/transcriptome/work/wanglp/Database/eggNOG/eggnogv4.proteins.all.fa -out blast.eggNOG.result -outfmt 6 -evalue 1e-5 -max_target_seqs 5 -num_threads 16"
echo "bsub -q VIP_p -R \"affinity[thread(16)]\" -e $query.swiss.e -o $query.swiss.o blastx -query $query -db /YZGROUP/personalbio/transcriptome/work/wanglp/Database/swissprot/uniprot_sprot.fasta -out blast.swissprot.xml -outfmt 5 -evalue 1e-5 -max_target_seqs 5 -num_threads 16"

