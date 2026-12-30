#!/bin/bash
#set -e
trap "kill 0" SIGINT
min=26
max=44
cpu=4

usage(){
    echo -e "Usage:"
    echo -e "\tsh $0 [-m 18] [-M 36] [-a TGGAATTCTCGGGTGCCAAGG] [-c config] [-o outdir]"
    echo -e "Description:"
    echo -e "\tmiRNA filter program for bioo kit\nOptions:"
	echo -e "\t-h: help information"
    echo -e "\t-a: adaptor sequence"
    echo -e "\t-m: minum length default:18"
    echo -e "\t-M: maxum length default:36"
    echo -e "\t-c: config file:colum1~4 are sample, fastq.gz, group, flag"
    echo -e "\t-o: output dir"
	echo -e "\t-t: cpu number default:4"
    exit 1
}


# 程序终止结束后台子进程
:<<eof
declare -a subs
kill_subs(){
	for pid in ${subs[@]}
	do
		kill $pid
	done
	exit 0
}
eof

# filter sample fastq min max adaptor outdir flag
filter(){
	#echo $1 $2 $3 $4 $5 $6 $7
	cutadapt -a $5 -o $6/$1.trim1.fq --minimum-length $3 -M $4 $2 && cutadapt -u 4 -u -4 $6/$1.trim1.fq |pigz -c -f -p 4 > $6/$1.fq.gz
	pigz -dc -p  4 $6/$1.fq.gz|paste - - - -| awk 'BEGIN{OFS=FS="\t"}{a[$2]++;}END{for(i in a ){print i,a[i]}}' | awk -F "\t" '{a[length($1)]++;b[length($1)]+=$2}END{for(i in a){print i"\t"b[i]"\t"a[i]}}' | sort -k1 -n |sed '1iLength\tTotal\tUnique' > $6/$1.count 
	raw=`pigz -dc -p 4 $2|perl -alne 'next unless $.%4 == 2;$n++;END{print $n}'`  
	clean=`pigz -dc -p 4 $6/$1.fq.gz|perl -alne 'next unless $.%4 == 2;$n++;END{print $n}'` 
	Rscript /PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/sRNA_tools/sRNA_plot_length_distribution.R $6/$1.count $6/$1
	echo -e "$1\t$7\t$raw\t$clean" > $6/$1.tmp.stat
}

while getopts 'h:a:m:M:c:o:t:' OPT;do
    case $OPT in
        h) usage;;
        a) adaptor="$OPTARG";;
        m) min=$(($OPTARG + 8 ));;
        M) max=$(($OPTARG + 8 ));;
        c) conf="$OPTARG";;
        o) outdir="$OPTARG";;
		t) cpu="$OPTARG";;
        ?) usage;;
    esac
done
	#echo $adaptor $min $max $conf $outdir $cpu

#	if [[ ! test $conf ]] || [[ ! test $adaptor ]] || [[ ! test $outdir ]]
if [[ ! $conf ]] || [[ ! $outdir ]] || [[ ! $adaptor ]] || [ $# == 0 ]
then
	usage
fi
#echo $conf $adaptor $outdir

mkdir -p $outdir/LOG
i=0
for s in `cut -f1 $conf|sed '/^$/d'`
do
	line=(`grep -P "^$s\t" $conf|sed 's/\t/ /'`)
	filter ${line[0]} ${line[1]} $min $max $adaptor $outdir ${line[3]} > $outdir/LOG/${line[0]}.log 2>&1 &
	i=$(($i+1))
	if [ $i -gt $(($cpu - 1)) ]
	then
		#echo "wait......"
		wait
		#echo "next......"
		i=0
	fi
	
done
wait
cut -f1 $conf |sed "/^$/d" |sed "s#^#$outdir/#;s/$/.tmp.stat/"|tr "\n" " "|sed "s/^/cat /" |sh |sed "1iSample\tFlag\traw reads\tclean reads" > $outdir/reads_count.summary &
wait
rm $outdir/*.tmp.stat &
wait




