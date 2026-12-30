#perl fq_split.pl ../Merged_Data/G1_A_R1.fastq.gz ../Merged_Data/G1_A_R2.fastq.gz G1_A  1.30435e+09
#perl fq_split.pl ../Merged_Data/G1_B_R1.fastq.gz ../Merged_Data/G1_B_R2.fastq.gz G1_B  8.55738e+08
#perl fq_split.pl ../Merged_Data/G1_C_R1.fastq.gz ../Merged_Data/G1_C_R2.fastq.gz G1_C  9.89946e+08
#perl fq_split.pl ../Merged_Data/G2_A_R1.fastq.gz ../Merged_Data/G2_A_R2.fastq.gz G2_A  8.13637e+08
#perl fq_split.pl ../Merged_Data/G2_B_R1.fastq.gz ../Merged_Data/G2_B_R2.fastq.gz G2_B  5.72623e+08
#perl fq_split.pl ../Merged_Data/g2_C_R1.fastq.gz ../Merged_Data/g2_C_R2.fastq.gz g2_C  6.43417e+08
#perl fq_split.pl ../Merged_Data/G2_C_R1.fastq.gz ../Merged_Data/G2_C_R2.fastq.gz G2_C  7.768e+08
#perl fq_split.pl ../Merged_Data/g3_A_R1.fastq.gz ../Merged_Data/g3_A_R2.fastq.gz g3_A  9.40949e+08
#perl fq_split.pl ../Merged_Data/g3_B_R1.fastq.gz ../Merged_Data/g3_B_R2.fastq.gz g3_B  7.77075e+08
#perl fq_split.pl ../Merged_Data/g3_C_R1.fastq.gz ../Merged_Data/g3_C_R2.fastq.gz g3_C  6.85069e+08
perl fq_split.pl ../Merged_Data/g4_A_R1.fastq.gz ../Merged_Data/g4_A_R2.fastq.gz g4_A  9.73129e+08
#perl fq_split.pl ../Merged_Data/g4_B_R1.fastq.gz ../Merged_Data/g4_B_R2.fastq.gz g4_B  1.14742e+09
#perl fq_split.pl ../Merged_Data/g4_C_R1.fastq.gz ../Merged_Data/g4_C_R2.fastq.gz g4_C  8.75747e+08

Quick_Sbatch.pl -i fastp.sh -p 4 
