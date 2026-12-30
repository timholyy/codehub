name=$1
faa=$2
#mkdir NR CARD VFDB
mkdir  CARD VFDB
cd CARD
cp ../$faa .
perl /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/card/Antibiotic_prediction.pl $faa $name 
cd ..
cd VFDB
cp ../$faa .

python /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/vfdb/VFDB_detect_v2.py  -q $faa -d /PERSONALBIO/work/genome/g01/database/BacCompleteGenome/vfdb/vfdb_20230214/VFDB_setA_pro.fas -o ${name}

cd ..
 
#cd NR
#cp ../$faa .
#
#sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nr/Anno_Bac_NR.sh $faa $name
#cd ..
