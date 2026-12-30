cut -f 2 ../pop_map|sort -u|xargs -i vcftools --vcf ../5_SNP/Total.final_snps.vcf --out {} --keep {}.list --max-missing 0.001 --recode;
cut -f 2 ../pop_map|sort -u|xargs -i vcftools --vcf {}.recode.vcf  --window-pi 20000 --window-pi-step 5000  --out {}.pi.txt;
perl -alne '$hash{$F[1]}++;END{@a=sort keys %hash;foreach $x(0..$#a-1){map{print "sh /PERSONALBIO/work/genome/g04/bin/Evo/sweep.sh ",$a[$x]," ",$a[$_]}($x+1..$#a)}}' ../pop_map > run.sh;
ParaFly -c run.sh -CPU 5;
