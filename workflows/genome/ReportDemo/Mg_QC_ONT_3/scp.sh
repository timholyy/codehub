
if [ $# -ne 1 ];then
    echo "Usage: sh $0 <sample_list>" && exit 1
fi

mkdir scp
ln -s $(realpath report) ./scp

for SAMPLE_NAME in $(cat $1);do
    mkdir -p scp/${SAMPLE_NAME}/nanopore
    
    
    WD=$PWD/$SAMPLE_NAME

   	ln -s $(realpath ${SAMPLE_NAME}/nanopore/{*fastq.gz,*.summary,reads_length.p*,md5*}) scp/${SAMPLE_NAME}/nanopore

   
    
done



