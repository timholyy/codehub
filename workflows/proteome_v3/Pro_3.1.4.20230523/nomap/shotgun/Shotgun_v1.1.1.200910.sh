#!/bin/bash

#set -e
while getopts "i:s:d:t:" opt;do
        case $opt in
                i)
                        id=$OPTARG
                        ;;
                s)
                        species=$OPTARG
                        ;;
		d)
                        db_path=$OPTARG
                        ;;
                t)
                        type_species=$OPTARG
                        ;;
         esac
done

program_path=`dirname $0`
ori_path=`pwd`

echo "shotgun.sh-g $id -k $species -d $db_path $noenrich" > command.txt
if [ ! $nthread ];then
        nthread=16
fi

if [ ! -e go.success.ok ];then
        if [ ! $noenrich ];then
                bash /database/proteome/code_Version2/GO/go_annotation.sh -f go -i $id -d $db_path -p $nthread -n 1
                if [ "$?" -ne 0 ]; then
                        echo "Error : GO is failed and exit, please try it again !!!"
                        exit 1
                else
                        touch go.success.ok
                fi
        else

                bash /database/proteome/code_Version2/GO/go_annotation.sh -f go -n -i $id -d $db_path -p $nthread -n 1
                if [ "$?" -ne 0 ]; then
                        echo "Error : GO is failed and exit, please try it again !!!"
                        exit 1
                else
                        touch go.success.ok
                fi
        fi
fi

                                               
#### KEGG ####

if [ ! -e kegg.success.ok ];then
        if [ ! $noenrich ];then
                bash /database/proteome/code_Version2/KEGG/Shotgun_kegg_annotation.sh -s $species -t $type_species -n 1
                if [ "$?" -ne 0 ]; then
                        echo "Error : KEGG is failed and exit, please try it again !!!"
                        exit 1
                else
                        touch kegg.success.ok
                fi
        else
               bash /database/proteome/code_Version2/KEGG/Shotgun_kegg_annotation.sh -n -s $species -t $type_species -n 1
                if [ "$?" -ne 0 ]; then
                        echo "Error : KEGG is failed and exit, please try it again !!!"
                        exit 1
                else
                        touch kegg.success.ok
                fi
        fi
fi

#### 报告及附件 ####        
for folder3 in `ls -d */`
do
	mkdir -p ./报告及附件/${folder3}/kegg/
	mkdir -p ./报告及附件/${folder3}/go/
	cp ${folder3}/go/GOLevel2.pdf ./报告及附件/${folder3}/go/
	cp ${folder3}/go/GOLevel2.png ./报告及附件/${folder3}/go/
	cp ${folder3}/go/GO.xlsx ./报告及附件/${folder3}/go/
	cp ${folder3}/kegg/TopMapStat.png ./报告及附件/${folder3}/kegg/
	cp ${folder3}/kegg/TopMapStat.pdf ./报告及附件/${folder3}/kegg/
        cp ${folder3}/kegg/kegg.xlsx ./报告及附件/${folder3}/kegg/
done
cd $ori_path







