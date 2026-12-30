#!/bin/sh
#SBATCH -J 样本
#SBATCH -c 4
#SBATCH -n 1
#SBATCH -p Batch6
#SBATCH -o test.o
#SBATCH -e test.e
#SBATCH --time=24:00:00
name=$1
protein=`realpath $2`
mkdir -p 4_FunctionElements/1_gene
cd 4_FunctionElements/1_gene
cp $protein ./
cd -
mkdir 7_Annotation
cd 7_Annotation
mkdir  1_NR 2_eggNOG 3_KEGG 4_SwissProt 5_GO 6_TCDB 7_Pfam 8_PHI
cd 1_NR
sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nr/Anno_Bac_NR.sh $protein $name

cd ../2_eggNOG
sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/eggcog/Anno_Bac_eggNOG.sh $protein $name

cd ../4_SwissProt
sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/swissprot/Anno_Bac_SwissProt.sh $protein $name
cd ../
eggnog_result=`realpath 2_eggNOG/${name}.annotation.xls`
cd 5_GO
sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/go/Anno_Bac_GO.sh $eggnog_result  $name 

cd ../6_TCDB
sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/tcdb/Anno_Bac_TCDB.sh $protein ${name} 

cd ../7_Pfam
sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pfam/Anno_Bac_Pfam.sh $protein 


cd ../8_PHI
sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/phi/Anno_Bac_PHI.sh $protein ${name} 
cd ..
