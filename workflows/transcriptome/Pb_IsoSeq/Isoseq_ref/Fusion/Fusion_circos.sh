#
outdir=$1
hrds=$2
perl -alne 'next if $.==1;($g,$t)=$F[0]=~/(\S+)\.(\d+)/;$hash{$g}{$t}=$F[6];END{foreach $y(keys %hash){print join("\t",$y,join("\t",map{$hash{$y}{$_}}sort keys %{$hash{$y}}))}}'  ${outdir}/filtered.fusion_classification.txt > ${outdir}/anno
perl -alne '($x)=$_=~/transcript_id \"(\S+)\"/;($g,$t)=$x=~/(\S+)\.(\d+)/;$hash{$g}{$t}=$F[0].":".$F[3]."-".$F[4].":".$F[6];END{foreach $y(keys %hash){print join("\t",$y,join("|",map{$hash{$y}{$_}}sort keys %{$hash{$y}}))}}' ${outdir}/filtered.fusion.gff |awk 'FNR==NR{a[$1]=$0}FNR<NR{$1=a[$1];OFS="\t";print}' - ${outdir}/anno  > ${outdir}/fusion.loci.txt
less ${outdir}/fusion.loci.txt | sed 's#:-|#\t#' | sed 's#:+|#\t#' | awk -F '[\t:-]' -v OFS='\t' '{print $1, $2, $3, $1, 0"\n"$1,$5,$6,$1,0}' | sed '1 i isoform\tchr\tstart\tgene\tscore' > ${outdir}/circos_prep
/PERSONALBIO/work/transcriptome/t00/software/local/bin/Rscript  /PERSONALBIO/work/transcriptome/t00/software/pipline/Pb_IsoSeq/Isoseq_ref/Fusion/fusion_circle.r ${outdir}/circos_prep  ${hrds} ${outdir}
