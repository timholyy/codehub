name=$1
if [[ -d "./nanopore"  || -d "./pacbio" ]];then

mkdir -p  9_Circos/data
cp 6_SubSystem/1_CAZy/${name}.cazy.parse.anno.xls 5_FunctionalElements/10_Final_result/${name}.final.gff3  8_Annotation/2_eggNOG/${name}.KOG_annotations.xls 6_SubSystem/3_DFVF/dfvf.xls 8_Annotation/5_GO/${name}.GO_annotation.xls  9_Circos/data
/PERSONALBIO/work/genome/g00/software/biosoftware/bioawk/bioawk -c fastx '{print $name,length($seq),gc($seq)}' 4_Assembly/${name}.scaffolds.fna  |awk '$2 > 1000000'  |cut -f 1   > 9_Circos/data/id 

cd 9_Circos/data/
perl /PERSONALBIO/work/genome/g10/jiangjj/project/BacCompleteGenome/src/list2fasta_ref.pl id ../../4_Assembly/${name}.scaffolds.fna need.fasta
cp /PERSONALBIO/work/genome/g10/proj_doing/00_OnlyAnalyze/08_Fungi/bin/* .
perl /PERSONALBIO/work/genome/g10/proj_doing/00_OnlyAnalyze/08_Fungi/bin/fa_oneline.pl need.fasta | grep '>' | sed -e 's/>/chr\t-\t/g' | sed -e 's/_Len\:/\t1\t0\t/g' | sed -e 's/$/\tchr1/g' | awk '{print "chr\t-\tscaffold"NR"\t"NR"\t0\t"$6"\tchr"NR}' > karyotype.txt
cut -f 1,3 ${name}.KOG_annotations.xls | sed -e '1d' | sed -e 's/\.t/\.g/g' > list_cog
perl gene2cogcolor.pl ${name}.final.gff3 list_cog > gene.txt
cut -f 1,5 ${name}.cazy.parse.anno.xls | sed -e '1d' | sed -e 's/\.t/\.g/g' > list_cazy
perl gene2cazycolor.pl ${name}.final.gff3 list_cazy > cazy.txt
cut -f 1,6 dfvf.xls | sed -e '1d' | sed -e 's/\.t/\.g/g' > list_dfvf
perl gene2vfdf.pl ${name}.final.gff3 list_dfvf > dfvf.txt
python /PERSONALBIO/work/genome/g10/proj_doing/00_OnlyAnalyze/08_Fungi/bin/gcskewCalc.py -f need.fasta  >raw_gc.txt
cut -f 1,2,3,5 raw_gc.txt > gcskew.txt
awk -F "\t" 'BEGIN{OFS="\t";avg=0.35}{gc=$4-avg;print $1,$2,$3,gc}' raw_gc.txt >gc.txt

cd ../
/PERSONALBIO/work/genome/g00/software/biosoftware/circos/circos-0.69-3/bin/circos -conf /PERSONALBIO/work/genome/g10/proj_doing/00_OnlyAnalyze/08_Fungi/bin/circos.conf
cd ../

else
touch Eukdraft

fi 