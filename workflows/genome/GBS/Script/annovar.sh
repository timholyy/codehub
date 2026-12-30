perl /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/convert2annovar.pl -format vcf4old 5_SNP/Total.final_snps.vcf -out 5_SNP/Total_final_snp.avinput -includeinfo -withzyg;
perl /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/annotate_variation.pl -geneanno --comment -buildver Anno 5_SNP/Total_final_snp.avinput 0_Reference;
perl /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/convert2annovar.pl -format vcf4old 6_INDEL/Total.final_indels.vcf -outfile 6_INDEL/Total_final_indel.avinput -includeinfo -withzyg;
perl /PERSONALBIO/work/genome/g00/software/biosoftware/annovar/annovar2017/annotate_variation.pl -geneanno --comment -buildver Anno 6_INDEL/Total_final_indel.avinput 0_Reference;
samples=$( grep '#CHROM' 5_SNP/Total.final_snps.vcf | cut -f10- );
cat 6_INDEL/Total_final_indel.avinput.exonic_variant_function | cut --complement -f 1,5,6,7,8,9,10,12,15,16,17 | sed "1i\mutation_type\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 6_INDEL/All.indel.exonic_variant;
cat 5_SNP/Total_final_snp.avinput.exonic_variant_function     | cut --complement -f 1,5,6,7,8,9,10,12,15,16,17 | sed "1i\mutation_type\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 5_SNP/All.snp.exonic_variant
cat 6_INDEL/Total_final_indel.avinput.variant_function        | cut --complement -f 4,5,6,7,8,9,11,14,15,16    | sed "1i\region\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 6_INDEL/All.indel.variant
cat 5_SNP/Total_final_snp.avinput.variant_function            | cut --complement -f 4,5,6,7,8,9,11,14,15,16    | sed "1i\region\tgene\tchrom\tpos\tref\talt\tformat\t$samples" > 5_SNP/All.snp.variant
