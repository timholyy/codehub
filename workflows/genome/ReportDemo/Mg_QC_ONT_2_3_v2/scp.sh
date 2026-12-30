
if [ $# -ne 1 ];then
    echo "Usage: sh $0 <sample_list>" && exit 1
fi

mkdir scp
ln -s $(realpath report) ./scp

for SAMPLE_NAME in $(cat $1);do
    mkdir -p scp/${SAMPLE_NAME}/{1_RawData,2_HQData,nanopore}
    cd scp/${SAMPLE_NAME}/1_RawData
    ln -s ../../../${SAMPLE_NAME}/1_RawData/{QC,${SAMPLE_NAME}*gz,${SAMPLE_NAME}*summary,*md5*} .
    cd ../../../
    #md5sum ${SAMPLE_NAME}/1_RawData/${SAMPLE_NAME}*gz > scp/${SAMPLE_NAME}/1_RawData/md5.txt

    ln -s $(realpath ${SAMPLE_NAME}/2_HQData/{${SAMPLE_NAME}*gz,${SAMPLE_NAME}*summary,*md5*}) scp/${SAMPLE_NAME}/2_HQData
    #md5sum ${SAMPLE_NAME}/2_HQData/${SAMPLE_NAME}*gz > scp/${SAMPLE_NAME}/2_HQData/md5.txt
    WD=$PWD/$SAMPLE_NAME

   	ln -s $(realpath ${SAMPLE_NAME}/nanopore/{*fastq.gz,*.summary,reads_length.p*,md5*}) scp/${SAMPLE_NAME}/nanopore

   
    
done



