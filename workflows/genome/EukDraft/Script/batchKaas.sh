#!/bin/sh
## Chendl 2022.8.9

if [ $# -ne 1 ];then
    echo "Usage: sh $0 <sample_list>" && exit 1
fi

SAMPLE_LIST=$1

for SAMPLE_NAME in $(cat $SAMPLE_LIST);do
    cd $SAMPLE_NAME/8_Annotation/3_KEGG/
    nohup /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/kassAutov3.py $SAMPLE_NAME ../../5_FunctionalElements/10_Final_result/$SAMPLE_NAME.protein_final.faa eukaryotes > kaas.log 2>&1 &
    cd -
done
