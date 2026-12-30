
#在样本名目录下运行
pac=$1
sh rm_mv_file.sh
rm -rf rm_mv_file.sh
for i in `find ./ -name "test.e"`; do rm -rf ${i}; done
for i in `find ./ -name "test.o"`; do rm -rf ${i}; done
cd 2_HQData
md5sum *.gz > md5.txt
mkdir Hqdata
mv * Hqdata
cd ..
for i in `find ./ -name "*jjj*"`; do rm -rf ${i}; done
for i in `find ./ -name "*nohup.out*"`; do rm -rf ${i}; done
rm -rf annotation/*/5*/1*/blastp.out
rm -rf annotation/*/5*/2*/*.detail
rm -rf annotation/*/5*/3*/{*id,*.phages,prophage_card.xls,prophage_vfdb.xls,prophage.xls}
rm -rf ./annotation/*/7*/1*/{all_nr.xls,nr.species.txt,all.xls}
rm -rf annotation/*/5*/4*/{*_id,*fasta,*gbf,*.tbl,island_*,sort_all.gff3,island.xls,GI_tmp}
rm -rf annotation/*/4_FunctionElements/3_CRISPRs/{*index*,*.fna*,*_*,*re*,*vmatch*}
rm -rf annotation/*/4_FunctionElements/1_gene/{url*,nohup.out,ghostdriver.log}
rm -rf annotation/*/7_Annotation/3_KEGG/{url*,nohup.out,ghostdriver.log}
rm -rf 1*/*html  1*/*json
rm -rf a*/*/7*/6*/draw.class.tcdb a*/*/7*/6*/Rplots.pdf
for i in `find ./ -name "Cov.e*"`; do rm -rf ${i}; done
for i in `find ./ -name "Cov.o*"`; do rm -rf ${i}; done
rm -rf survey/test
mv survey/ 2_HQData/Survey
for i in `find ./ -name "Rplots.pdf"`; do rm -rf ${i}; done
for i in `find ./ -name "*_number"`; do rm -rf ${i}; done
rm -rf annotation/*/4_FunctionElements/4_Repeats/RepeatMasker/{*.fasta,*.fasta.cat,list1}
rm -rf annotation/*/4_FunctionElements/4_Repeats/TRF/*.fasta
#rm -rf annotation/*/5*/2*/url*
cd 1_RawData/
md5sum *R*.gz > md5.txt
mkdir illumina
mv * illumina
if [[ $pac == pac ]];then
mv illumina/pacbio .
cd pacbio 
md5sum *.gz *.bam > md5.txt
cd ../../
else
mv illumina/nanopore .
cd nanopore
md5sum *.gz > md5.txt
cd ../../

fi
tar -czf report.tar.gz  report
rm -rf rm_re.sh 

