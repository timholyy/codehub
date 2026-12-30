#!/bin/sh
#Motif analysis by MOMO
#
#所需文件:蛋白数据库(文件名将作为背景物种信息);
#         从SequenceWindow中整理出的motif序列.
#
#parameter: 1: fasta 2: modify type 3: occurrences
#
#cd进入所在motif文件夹后使用此脚本
#momo使用网页版默认参数,出现次数默认设置50,significance默认设置0.00018
#
program_path=`dirname $0`
ori_path=`pwd`

if [ $# != 3 ];then
    echo "\n修饰类型简写:"
    echo 磷酸化：pho
    echo 乙酰化：ace
    echo 泛素化：ubi
    echo 糖基化：gly
    echo 琥珀酰化:suc
    echo 酪氨酸磷酸化:phoy"\n"--------------------------------------------
    echo 运行需要3个参数，当前参数数目：$#
    echo 'Parameter: 1: fasta 2: modify type 3: occurrences'"\n"
else
    for i in `ls -d */`
    do
    if [ $i == motif/ ];then
        cd $i
        momo motifx -oc . --verbosity 1 --width 13 --protein-database $ori_path/$1 --eliminate-repeats 13 --min-occurrences $3 --harvard --score-threshold 0.000001 motif.txt
        python3 $program_path/motif_momo2docx_newlogo.py -m $2 -o $3 -s 0.000001 -b ${1%.*} -d ./
        cd -
    elif [ -e $i/motif ];then
        if [ -e $i/motif/motif.txt ];then
            cd $i/motif
            momo motifx -oc . --verbosity 1 --width 13 --protein-database $ori_path/$1 --eliminate-repeats 13 --min-occurrences $3 --harvard --score-threshold 0.000001 motif.txt
            python3 $program_path/motif_momo2docx_newlogo.py -m $2 -o $3 -s 0.000001 -b ${1%.*} -d ./
            cd -
        else
            for j in `ls -d $i/motif/*/`
            do
                echo $i/motif/$j
                cd $j
                echo `pwd`
                momo motifx -oc . --verbosity 1 --width 13 --protein-database $ori_path/$1 --eliminate-repeats 13 --min-occurrences $3 --harvard --score-threshold 0.000001 motif.txt
                python3 $program_path/motif_momo2docx_newlogo.py -m $2 -o $3 -s 0.000001 -b ${1%.*} -d ./
                cd -
            done
        fi
    fi
       done
fi

#echo $1,$2,$3,$4
#momo motifx -oc . --verbosity 1 --width 13 --protein-database $1 --eliminate-repeats 13 --min-occurrences $4 --harvard --score-threshold 1.8E-4 $2
#python3 /database/proteome/code/MoMo/motif_momo2docx.py -m $3 -o $4 -s 0.00018 -b ${1%.*} -d ./
