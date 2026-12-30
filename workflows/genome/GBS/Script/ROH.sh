sh /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Evo/ROH.sh ../5_SNP/Total.final_snps.vcf $(awk '{a+=$2}END{print int(a/1000)}' ../0_Reference/Genome.fasta.fai) ../pop_map;
