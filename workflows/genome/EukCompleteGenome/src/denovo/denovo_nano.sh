name=$1
fasta=`realpath $2`
size=$3
ls ${fasta} >input.fofn
cp /PERSONALBIO/work/genome/g00/Script_project/EukCompleteGenome/src/denovo/run.nano.cfg run.cfg  
/PERSONALBIO/work/genome/g00/software/biosoftware/NextDenovo/NextDenovo/bin/seq_stat -f 1kb -g ${size}M -d 80 input.fofn >log.txt

numseed=`cat log.txt |tail -1 |awk '{print $(NF-1)}'`
sed -i "s/numseed/${numseed}/g" run.cfg  

sed -i "s/numsize/${size}/g" run.cfg  

/PERSONALBIO/work/genome/g00/software/biosoftware/NextDenovo/NextDenovo/nextDenovo run.cfg



