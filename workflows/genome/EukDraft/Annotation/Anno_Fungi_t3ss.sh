#name=$1
#awk 'BEGIN{FS="\t";OFS="\t"}NR==FNR{a[$6]=$6;b[$6]=$1;c[$6]=$2}NR>FNR{if($6 == a[$6]){print b[$6],c[$6],$0}}' ../../*_Annotation/4_SwissProt/${name}.swiss_fmt0.result.xls /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/t3ss/tnss_table_20221117.txt  |sed "s/Hit_name/Uniprot ID/g"  >T3SS.txt
protein=$1
name=$2
source /PERSONALBIO/work/genome/g00/software/local/anaconda3/bin/activate EffectiveT3 
cp -r /PERSONALBIO/work/genome/g00/software/local/anaconda3/envs/EffectiveT3/share/effectivet3-1.0.1-0/module .
java -jar /PERSONALBIO/work/genome/g00/software/local/anaconda3/envs/EffectiveT3/share/effectivet3-1.0.1-0/TTSS_GUI-1.0.1.jar -f $protein  -m TTSS_STD-2.0.2.jar -t sensitive -q -o raw.txt
sed -i  "s/; /\t/g" raw.txt
sed -i "s/;/\t/g"  raw.txt
cat raw.txt  |awk -F "\t" -va=$name '{print a"\t"$1"\t"$2"\t"$3"\t"$4}' |sed "1d" |sed "1iSeq ID\torf_name\tDescription\tScore\tis secreted"> T3SS.txt