outdir=$1
cd ${outdir}/06_DEG/venn

for m in `ls ${outdir}/07_Enrichment/|grep -v "\.DOWN$"|grep -v "\.UP$"|xargs`; do cat ${outdir}/06_DEG/DE_list/${m}.Up_list ${outdir}/06_DEG/DE_list/${m}.Down_list > ${outdir}/06_DEG/venn/$m; done

cat ${outdir}/venn_list | awk '{print "Rscript /PERSONALBIO/work/transcriptome/t00/software/pipline/Ref_NoRef_auto/Ref/venn_list.R", $0}' > ${outdir}/06_DEG/venn/venn.sh

sh ${outdir}/06_DEG/venn/venn.sh

cp *__venn.p[dn][fg] ${outdir}//report/result/mRNA/2_DEG/Venn/

cd ${outdir}

