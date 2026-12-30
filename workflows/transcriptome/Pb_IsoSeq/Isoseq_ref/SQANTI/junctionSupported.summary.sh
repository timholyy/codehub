outdir=$1
echo -e "Sample\tWithout sample support\tAll sample support\tTotal junction" > ${outdir}/04_SQANTI/junctionSupported.summary
for i in `ls -d ${outdir}/04_SQANTI/*/map.collapsed.filtered_classification.txt|xargs` ${outdir}/04_SQANTI/Merge/all_samples.chained_classification.txt
	do 
		sample_dir=`dirname ${i}`
		sample_id=`basename ${sample_dir}`
		without_sample_support=`less ${i}|csvtk -t freq -f 18|egrep -v "NA|min_sample_cov"|sort -k1,1 -V|sed -n '1p'|cut -f2`
		All_sample_support=`less ${i}|csvtk -t freq -f 18|egrep -v "NA|min_sample_cov"|sort -k1,1 -V|sed -n '$p'|cut -f2`
		Total_junction=`less ${i} |cut -f18|egrep -v "NA|min_sample_cov"|wc -l`
		echo -e "${sample_id}\t${without_sample_support}\t${All_sample_support}\t${Total_junction}" >> ${outdir}/04_SQANTI/junctionSupported.summary
	done
		

