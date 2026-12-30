mkdir scp && cd scp
ln -s ../report .
cat ../list | while read i
do
	mkdir -p ${i}/1_RawData
	mkdir -p ${i}/2_HQData
	mkdir -p ${i}/3_Assembly

#1_RawData
	cd ${i}/1_RawData
	ln -s ../../../${i}/1_RawData/{QC,*gz,md5.txt,*summary} .
	cd ..
#2_HQData
	cd 2_HQData
	ln -s ../../../${i}/2_HQData/{*gz,md5.txt,*summary} .
	cd ..
#3_Assembly
	cd 3_Assembly
	ln -s ../../../${i}/3_Assembly/{${i}*fasta,${i}.summary*} .
	cd ../..
done
