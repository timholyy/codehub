outdir=$1
mkdir ${outdir}/04_DEG/venn

for m in `ls -d ${outdir}/05_Enrichment/*_vs_*|grep -vE ".UP|.DOWN"|xargs -i basename {}|xargs`; do cat ${outdir}/05_Enrichment/${m}/${m}.Up.xls ${outdir}/05_Enrichment/${m}/${m}.Down.xls|cut -f1|sed '/ID/d' > ${outdir}/04_DEG/venn/$m; done

cat ${outdir}/venn_list | awk '{print "Rscript /PERSONALBIO/work/transcriptome/t00/software/pipline/Ref_NoRef_auto/NoRef/venn_list.R", $0}' > ${outdir}/04_DEG/venn/venn.sh
cd ${outdir}/04_DEG/venn/
sh ${outdir}/04_DEG/venn/venn.sh

cp *__venn.p[dn][fg] ${outdir}/report/result/4_DEG/Venn/

cd ${outdir}

