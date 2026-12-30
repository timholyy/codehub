name=$1
faa=`realpath $2`
mkdir NR 
 
cd NR
sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nr/Anno_Bac_NR.sh $faa $name
cd ..
