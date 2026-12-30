indir=$1
outdir=$2
tmpdir=$3
cp $indir/06_DEG/DESeq/*DE_results $outdir/5_diffExp/5.1_diffExp/
rename 'DE_results' 'DE_results.xls' $outdir/5_diffExp/5.1_diffExp/*DE_results
