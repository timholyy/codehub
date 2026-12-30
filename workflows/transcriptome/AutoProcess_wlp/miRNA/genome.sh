
# piRNA
http://www.regulatoryrna.org/database/piRNA/download.html (gga.bed.gz)
http://hgdownload-test.cse.ucsc.edu/goldenPath/galGal4/liftOver/galGal4ToGalGal5.over.chain.gz
liftOver piR_hg19_v1.0.bed hg19ToHg38.over.chain piR_hg38_v1.0.bed unmap
perl /home/Public/Database/genome/bin/piRNA_reshape.pl piR_hg38_v1.0.bed Homo_sapiens piR_hg38.database

# ncRNA
grep -P "\tgene\t" GTF|grep -P "snRNA|snoRNA|rRNA|tRNA" |cut -f 1,4,5,7,9 > ncRNA_gtf_temp
perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_extract_tRNA_annotation_through_ensembl_api.pl $species tRNAscan
cat ncRNA_gtf_temp tRNAscan > ncRNA_db

# piRNA
wget -c ftp://ftp.ensemblgenomes.org/pub/release-42/plants/mysql/vitis_vinifera_core_42_95_3/repeat_consensus.txt.gz
wget -c ftp://ftp.ensemblgenomes.org/pub/release-42/plants/mysql/vitis_vinifera_core_42_95_3/repeat_feature.txt.gz
wget -c ftp://ftp.ensemblgenomes.org/pub/release-42/plants/mysql/vitis_vinifera_core_42_95_3/seq_region.txt.gz

perl /home/R05/bin/miRNA/201901/script/sRNA_make_repeat_database.pl repeat_feature.txt.gz repeat_consensus.txt.gz seq_region.txt.gz vvi_repeat.database
perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_extract_tRNA_annotation_through_ensembl_api.pl vvi tRNA

# UTR
grep 'three_prime_utr' GTF/*gtf > UTR/UTR3.gtf
gffread -w UTR/UTR3.fa -g DNA/genomeNoSpace.fa UTR/UTR3.gtf
/home/Public/Database/genome/Gallus_gallus_5.88/UTR/UTR2gene.pl

#mRNA cdna
wget -c ftp://ftp.ensemblgenomes.org/pub/release-42/plants/fasta/vitis_vinifera/cdna/Vitis_vinifera.12X.cdna.all.fa.gz
/home/Public/Database/genome/Gallus_gallus_5.88/UTR/UTR2gene.pl

