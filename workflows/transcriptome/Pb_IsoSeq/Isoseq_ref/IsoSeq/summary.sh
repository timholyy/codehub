isoseq_outdir=$1
cat ${isoseq_outdir}/*/04_Cluster/cluster_summary.xls|sed  '1p;/High qulity isoforms/d' |csvtk -t transpose > ${isoseq_outdir}/all.HQ.summary
cat ${isoseq_outdir}/ccs/*.ROI.summary|sed  '1p;/Sample/d' > ${isoseq_outdir}/all.ROI.summary
