# In 5_SNP directory
ref=../0_Reference/Genome.fasta
realpath *.raw_variants.vcf | grep -v Total > vcf.list

# Call snp
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/picard/picard.jar MergeVcfs I=vcf.list O=Total.raw_variants.vcf R=${ref} D=../0_Reference/Genome.dict
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T SelectVariants -R ${ref} -V Total.raw_variants.vcf -selectType SNP -o Total.raw_snps.vcf

java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T VariantFiltration -R ${ref} -V Total.raw_snps.vcf --filterExpression "DP < 8 || QD < 2.0 || FS > 60.0 || MQ < 40.0 || HaplotypeScore > 13.0 || MappingQualityRankSum < -12.5 || ReadPosRankSum < -8.0" --filterName "LowQualFilter" -o Total.marked_snps.vcf
# Reseq
grep -vE "(LowQual|/2|/3)" Total.marked_snps.vcf > Total.final_snps.vcf 


# Call indel
[ -e ../6_INDEL ] || mkdir ../6_INDEL
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T SelectVariants -R ${ref} -V Total.raw_variants.vcf -selectType INDEL -o ../6_INDEL/Total.raw_indels.vcf
cd ../6_INDEL
java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/gatk/gatk-3.8/GenomeAnalysisTK.jar -T VariantFiltration -R ${ref} -V Total.raw_indels.vcf --filterExpression "DP < 5 ||QD < 2.0 || FS > 200.0 || ReadPosRankSum < -20.0" --filterName "LowQualFilter" -o Total.marked_indels.vcf
# Reseq
grep -vE "(LowQual|/[2-9])" Total.marked_indels.vcf > Total.final_indels.vcf
