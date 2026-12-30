#!/bin/bash
## Link all report server needed file to `scp` dir.
## Also do md5sum
## Chendl 2022.9.2

if [ $# -ne 1 ];then
    echo "Usage: sh $0 <sample_list>" && exit 1
fi

mkdir scp
for SAMPLE_NAME in $(cat $1);do
    mkdir -p scp/${SAMPLE_NAME}/{1_RawData,2_HQData,3_Assembly}
    cd scp/${SAMPLE_NAME}/1_RawData
    ln -s ../../../${SAMPLE_NAME}/1_RawData/{QC,${SAMPLE_NAME}*gz,${SAMPLE_NAME}*summary,md5*} .
    cd ../../../
    #md5sum ${SAMPLE_NAME}/1_RawData/${SAMPLE_NAME}*gz > scp/${SAMPLE_NAME}/1_RawData/md5.txt

    ln -s $(realpath ${SAMPLE_NAME}/2_HQData/{${SAMPLE_NAME}*gz,${SAMPLE_NAME}*summary,*md5*}) scp/${SAMPLE_NAME}/2_HQData
    #md5sum ${SAMPLE_NAME}/2_HQData/${SAMPLE_NAME}*gz > scp/${SAMPLE_NAME}/2_HQData/md5.txt
    WD=$PWD/$SAMPLE_NAME

    cd scp/$SAMPLE_NAME
    ln -s $WD/3_Assembly/$SAMPLE_NAME*{agp,fna,summary} 3_Assembly
    ln -s $WD/spades/blast/*depth_GC.png 3_Assembly
    ln -s $WD/spades/blast/spades_blast.xls 3_Assembly

    cd ../..
done

ln -s $(realpath report) ./scp
