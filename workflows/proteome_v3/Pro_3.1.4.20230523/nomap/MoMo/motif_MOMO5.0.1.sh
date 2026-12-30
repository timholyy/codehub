#!/bin/sh
#Motif analysis by MOMO
#
#所需文件:蛋白数据库(文件名将作为背景物种信息);
#         从SequenceWindow中整理出的motif序列.
#
#parameter: 1: fasta 2: motif.txt(derived from "Sequence Window") 3: modify type
#
#cd进入所在motif文件夹后使用此脚本
#momo使用网页版默认参数,出现次数默认设置50,significance默认设置0.00018
#

if [ $# != 4 ];then
    echo "\n修饰类型简写:"
    echo 磷酸化：pho
    echo 乙酰化：ace
    echo 泛素化：ubi
    echo 糖基化：gly"\n"--------------------------------------------
    echo 运行需要4个参数，当前参数数目：$#
    echo 'Parameter: 1: fasta 2: motif.txt(derived from "Sequence Window") 3: modify type 4: occurrences'"\n"
else
    echo 'Database:\t'$1'\nSequence:\t'$2'\nModifyType:\t'$3'\nOccurrence:\t'$4

    /home/cqin/local/meme5.0.1/bin/momo motifx -oc . --verbosity 1 --width 13 --protein-database $1 --eliminate-repeats 13 --min-occurrences $4 --harvard --score-threshold 1.8E-4 $2

    python3 /database/proteome/code_Version1/MoMo/motif_momo2docx.py -m $3 -o $4 -s 0.00018 -b ${1%.*} -d ./
fi

#echo $1,$2,$3,$4
#momo motifx -oc . --verbosity 1 --width 13 --protein-database $1 --eliminate-repeats 13 --min-occurrences $4 --harvard --score-threshold 1.8E-4 $2
#python3 /database/proteome/code/MoMo/motif_momo2docx.py -m $3 -o $4 -s 0.00018 -b ${1%.*} -d ./
