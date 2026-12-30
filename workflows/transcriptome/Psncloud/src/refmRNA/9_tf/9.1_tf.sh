indir=$1
outdir=$2
tmpdir=$3

cp $indir/09_TFs/TF.detail.xls $outdir/9_tf/9.1_tfDistribution/all.TF.xls
awk 'FNR>1{a[$3]++}END{for(x in a){print x"\t"a[x]}}' $indir/09_TFs/TF.detail.xls|perl -MJSON -alne 'push @{$hash{"plot_data"}},[$F[0],int($F[1])];END{$opt_hash{'utf8'} //= 1;$opt_hash{'pretty'} //=1;print to_json(\%hash, {utf8 => $opt_hash{'utf8'}, pretty => $opt_hash{'pretty'}})}' >  $outdir/9_tf/9.1_tfDistribution/data.json
