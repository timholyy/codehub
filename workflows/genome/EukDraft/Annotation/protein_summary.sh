sample=$1
maxevm=`for i in \`ls |grep 'evm' \`;do echo -e "$i\t\`cat ${i}/*final.gff3.summary.xls |grep 'Total Genes Number' |cut -f 2 \`";done |sort -k2 -n  -r |head -1|cut -f 1 `

for i in `ls |grep 'evm' `;do echo -e "$i\t`cat ${i}/*final.gff3.summary.xls |grep 'Total Genes Number' |cut -f 2 `";done |sort -k2 -n  -r >${sample}.summary


mkdir 10_Final_result
touch 10_Final_result/${maxevm}
cd ${maxevm}
cp *_final.fa* ../10_Final_result/
cp *.summary.xls ../10_Final_result/
cp *.final.gff3 ../10_Final_result/
touch ../protein.summary
echo -e "augustus\t`cat augustus.evm.gff3 |grep 'ID=gene' |wc`\ngenemark.gff3\t`cat genemark.gff3|grep 'gene' |wc`\nglimmerHMM.evm.gff3\t`cat glimmerHMM.evm.gff3 |grep 'ID=gene' |wc`\nsnap.evm.gff3\t`cat snap.evm.gff3 |grep 'ID=gene' |wc`\nexonerate.gff3\t`tail -2 exonerate.evm.gff3|head -1 |cut -f 9`\n"  > ../protein.summary

cd ../10_Final_result
Rscript /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/genelength.r  ${sample}.final.gff3 ${sample}.final.genelength

