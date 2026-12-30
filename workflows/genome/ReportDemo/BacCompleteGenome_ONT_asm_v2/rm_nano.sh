for i in `find ./ -name "*jjj*"`; do rm -rf ${i}; done
sh rm_mv_file.sh
cd 1_RawData/
md5sum *R*.gz > md5.txt
mkdir illumina
mv * illumina
mv illumina/nanopore .
cd nanopore
md5sum *.gz > md5.txt
cd ../../
cd 2_HQData
md5sum *.gz > md5.txt
cd ..
rm -rf rm_mv_file.sh
