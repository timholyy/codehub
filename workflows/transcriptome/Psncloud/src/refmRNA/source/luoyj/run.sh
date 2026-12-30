indir=$1 ##项目主目录
outdir=$2

##4_expression/4.4_fpkmDensity 运行R脚本生成json

Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T04/lyj_test/cloud/4_expression/4.4_fpkmDensity/density2json.r -i $indir/05_Expression/fpkm -o $outdir/4_expression/4.4_fpkmDensity/

##5_diffExp/5.1_diffExp 拷贝数据即可
#echo -e "SampleID\tSampleName\tDefaultGroup" >$outdir/5_diffExp/5.1_diffExp/input/map.tsv
#awk -F "\t" '{print $2,$2,$1}' OFS="\t" $indir/config/mRNA_group.txt >>$outdir/5_diffExp/5.1_diffExp/input/map.tsv
#awk -F "\t" '{print $1"_vs_"$2}' $indir/config/mRNA_contrast.txt >$outdir/5_diffExp/5.1_diffExp/input/compare.tsv
cp $indir/06_DEG/DESeq/*DE_results $outdir/5_diffExp/5.1_diffExp/
rename 'DE_results' 'DE_results.xls' $outdir/5_diffExp/5.1_diffExp/*DE_results

##5_diffExp/5.8_PPI 运行python脚本生成json和云平台结果文件
#ppi=`cat $indir/config/refCfg.ini |grep ppi= |sed 's#ppi=##g'`
#cp $ppi $outdir/5_diffExp/5.8_PPI/input/ppi.tsv
sh /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T04/lyj_test/cloud/5_diffExp/5.8_PPI/5.8_ppi.sh $indir $outdir/5_diffExp/5.8_PPI
python /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T04/lyj_test/cloud/5_diffExp/5.8_PPI/5.8_PPI_analysis.py $outdir/5_diffExp/5.8_PPI/5.8_PPI_analysis_default.conf

##7_structure/7.1_transcript 拷贝并压缩生成示例gtf
##example.gtf表头
head="Chr\tSource\tFeature\tStart\tEnd\tScore\tStand\tFrame\tAttribute"

##7_structure/7.2_newTranscript 拷贝并生成json
#cp $indir/08_Structure/newTranscriptAnnotation/newTranscript.fasta $indir/08_Structure/newTranscriptAnnotation/newTranscript.gtf $indir/08_Structure/newTranscriptAnnotation/newTranscript.Annotation.xls $indir/08_Structure/newTranscriptAnnotation/annotation.summary.xls $outdir/7_structure/7.2_newTranscript/
Rscript /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T04/lyj_test/cloud/7_structure/7.2_newTranscript/newtrans2json.r -n $indir/08_Structure/newTranscriptAnnotation/newTranscript.stat.txt -s $indir/08_Structure/newTranscriptAnnotation/annotation.summary.xls -i $outdir/7_structure/7.2_newTranscript/

##7_structure/7.3_UTR ##拷贝
#cp $indir/08_Structure/UTR_result $outdir/7_structure/7.3_UTR/UTR_result.xls

##7_structure/7.4_diffAS ##拷贝并生成json
#先把各比较组合结果拷贝并重命名为{DEgroup}.*.xls
#运行python脚本生成json
python /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T04/lyj_test/cloud/7_structure/7.4_diffAS/diffASTojson.py -i $outdir/7_structure/7.4_diffAS -o $outdir/7_structure/7.4_diffAS
