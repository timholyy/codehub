indir=$1 ##项目主目录
outdir=$2

ppi=`cat $indir/config/refCfg.ini |grep ppi= |sed 's#ppi=##g'`

echo -e  "{" >$outdir/5_diffExp/5.8_PPI/5.8_PPI_analysis_default.conf
echo -e  "    \"indir\":\"${outdir}/5_diffExp/5.2_diffStats\"," >>$outdir/5_diffExp/5.8_PPI/5.8_PPI_analysis_default.conf
echo -e  "    \"ppi\":\"${ppi}\"," >>$outdir/5_diffExp/5.8_PPI/5.8_PPI_analysis_default.conf
echo -e  "    \"score\":\"0.95\"," >>$outdir/5_diffExp/5.8_PPI/5.8_PPI_analysis_default.conf
echo -e  "    \"outdir\":\"${outdir}/5_diffExp/5.8_PPI\"" >>$outdir/5_diffExp/5.8_PPI/5.8_PPI_analysis_default.conf
echo -e  "}" >>$outdir/5_diffExp/5.8_PPI/5.8_PPI_analysis_default.conf
