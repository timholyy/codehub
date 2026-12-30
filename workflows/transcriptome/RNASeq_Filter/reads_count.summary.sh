outdir=$1
mv ${outdir}/Filter/reads_count.summary ${outdir}/Filter/reads_count.summary_bak && awk 'BEGIN{FS=OFS="\t"}NR==FNR{a[$1]=$2;next}{if($1 in a){print $1,a[$1],$3,$4}}' ${outdir}/library.txt  ${outdir}/Filter/reads_count.summary_bak |sed '1i Sample\tLibName\traw reads\tclean reads' >  ${outdir}/Filter/reads_count.summary
