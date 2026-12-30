indir=$1 ##项目主目录
outdir=$2

##生成配置文件
less ${indir}/config/mRNA_group.txt |awk '{FS=OFS="\t"}{print $2,$2,$1}' |sed '1i SampleID\tSampleName\tdefault' > ${indir}/config/map.tsv
###4_expression/4.1_expression

sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T10/test/psn_cloud/test/4_expression/4.1_expression/4.1_expression.sh $indir $outdir

###4_expression/4.2_fpkmDistribution

sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T10/test/psn_cloud/test/4_expression/4.2_fpkmDistribution/4.2_fpkmDistribution.sh $indir $outdir


###4_expression/4.3_geneBiotypeStat
awk '{for(i=1;i<=NF;i=i+1){a[NR,i]=$i}}END{for(j=1;j<=NF;j++){str=a[1,j];for(i=2;i<=NR;i++){str=str"\t"a[i,j]}print str}}' ${indir}/05_Expression/geneBiotype.stat.txt > ${outdir}/4_expression/4.3_geneBiotypeStat/geneBiotype.stat.xls

###5_diffExp/5.5_trend
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T10/test/psn_cloud/test/5_diffExp/5.5_trend/5.5_trend.sh  $indir $outdir


less ${indir}/08_Structure/SNP/result.stat.txt| sed -n '1,/^$/p'|sed '/^$/d' |sed -n '2,$p' > ${indir}/08_Structure/SNP/snp.stat.txt
less ${indir}/08_Structure/SNP/result.stat.txt| sed -n '/Indel/,/^$/p'|sed '$d'|sed -n '2,$p' > ${indir}/08_Structure/SNP/indel.stat.txt
less ${indir}/08_Structure/SNP/result.stat.txt| sed -n '/Genetype/,$p' > ${indir}/08_Structure/SNP/variantionStat.xls


#######################################8_variantions######################################
###8_variantions/8.1_SNP
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T10/test/psn_cloud/test/8_variantions/8.1_SNP/8.1_SNP.sh $indir $outdir

###8_variantions/8.2_InDel
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T10/test/psn_cloud/test/8_variantions/8.2_InDel/8.2_InDel.sh  $indir $outdir

###8_variantions/8.3_annovar
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T10/test/psn_cloud/test/8_variantions/8.3_annovar/8.3_annovar.sh $indir $outdir

###8_variantions/8.4_variantionStat
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T10/test/psn_cloud/test/8_variantions/8.4_variantionStat/8.4_variantionStat.sh $indir $outdir



