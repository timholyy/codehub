outdir=$1

Isoform=`less ${outdir}/03_Map/Merge/all_samples.chained.rep.fa|grep ">"|wc -l`
Predict_ORF=`less ${outdir}/08_Annotation/ORF/all_samples.chained.rep.fa.transdecoder.cds|grep ">"|wc -l`
prime5_partial=`less ${outdir}/08_Annotation/ORF/transdecoder.cds.fa|grep ">"|grep "ORF type:5prime_partial"|wc -l`
prime3_partial=`less ${outdir}/08_Annotation/ORF/transdecoder.cds.fa|grep ">"|grep "ORF type:3prime_partial"|wc -l`
Complete_ORF=`less ${outdir}/08_Annotation/ORF/transdecoder.cds.fa|grep ">"|grep "ORF type:complete"|wc -l`
internal=`less ${outdir}/08_Annotation/ORF/transdecoder.cds.fa|grep ">"|grep "ORF type:internal"|wc -l`
echo -e "Isoform\t${Isoform}\nPredict ORF\t${Predict_ORF}\nComplete ORF\t${Complete_ORF}\n3prime_partial\t${prime3_partial}\n5prime_partial\t${prime5_partial}\ninternal\t${internal}" > ${outdir}/08_Annotation/ORF/orf.summary
