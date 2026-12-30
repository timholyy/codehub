ARGS=$(getopt -a -o d:o:c:r:s:p:hi:b:t:g --long Data:,Outdir:,Contract:,Report:,Species:,Partner:,help,Time:,Batch:,Type:,Cellranger -- "$@")
eval set -- "${ARGS}"

species="hsa"
cellranger="null"
time="null"
report="null"
immunetype="TCR"
script="/PERSONALBIO/work/singlecell/s00/software/script/1.source"


function help()
{
  Usage="Usage: /PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe/stdPipe.V2.VDJ.sh [OPTION]  \n\
  Options:\n\
        [ -d | --Data=dir ]  \t\t-- 下机目录 \n \
        [ -o | --Outdir=dir ] \t-- 结果目录 \n \
        [ -c | --Contract=contract ] \t-- 合同号 \n \
        [ -r | --Report=report ]  \t-- 开题编号 \n \
	[ -i | --Time=time ]  \t-- 下机日期 \n \
        [ -s | --Species=species ]  \t-- 物种 \n \
        [ -t | --Type=type ]  \t-- 免疫类型TCR or BCR \n \
        [ -g | --Cellranger=cellranger ]  \t-- 是否只运行cellranger \n \
        [ -p | --Partner=partner ]  \t-- 委托单位\n \
        [ -b | --Batch=batch ]  \t-- batch\n \
        [ -h | --help ]  \t\t-- 帮助信息  \n \
        "
  echo  -e $Usage
  exit 2
}

while true
do
    echo "current $1"
    case "$1" in
        -d|--Data|-Data)
          data=$2
          echo $2
	      shift 2
          ;;
        -o|--Outdir|-Outdir)
          outdir=$2
          echo $2
	      shift 2
          ;;
        -c|--Contract|-Contract)
          contract=$2
          echo $2
	      shift 2
          ;;
        -r|--Report|-Report)
          report=$2
          echo $2
	      shift 2
          ;;
	-i|--Time|-Time)
	  time=$2
	  echo $2
	  shift 2
      ;;
	    -s|--Species|-Species)
	      species=$2
          echo $2
	      shift 2
	      ;;
        -t|--Type|-Type)
             immunetype=$2
             echo $2
             shift 2
             ;;
        -p|--Partner|-Partner)
          partner=$2
          echo $2
          shift 2
          ;;
        -b|--Batch|-Batch)
          batch=$2
          echo $2
          shift 2
          ;;
        -g|--Cellranger|-Cellranger)
          cellranger="true"
          echo $2
              shift 1
          ;;
        --)
	      shift
          echo "Invalid option"
	      break
          ;;
        -h|--help|-help)
          shift
          help
          exit 0
          ;;
	*)
            echo "Please check input parameters!"
            exit 1
            ;;
    esac
done

function preprocess()
{
    if [ ! -d $data ];then
        echo "下机数据路径不存在！！"
        exit 0
    fi
    if [ ! -d $outdir ];then
        echo "结果文件夹路径不存在！！"
        exit 0
    fi
    if [ ! -e $outdir/sample.txt ];then
	    echo "please create sample.txt"
	    exit 0
    fi
    if [ ! -e $outdir/sample_info.txt ];then
        echo "please create sample_info.txt"
        exit 0
	fi
    while read line
    do
        s=`echo ${line} | cut -d " " -f 1`
        mkdir -p $outdir/1.raw_data/${s}
    done < $outdir/sample.txt
}

dpath=$(cd $data/$contract/$report;pwd)
#opath=$(cd $outdir/$contract/$report;pwd)
opath=$(cd $outdir;pwd)
function rawfastq()
{
    mkdir $opath/log
    echo $dpath/$time
    if [ $time != "null" ];then
        perl ${script}/ClassifyRawdataToSampleID.pl -m $opath/sample.txt -r  $dpath/$time -o $opath > $opath/rawfastq.sh
    else
	if [ $report != "null" ];then
            perl ${script}/ClassifyRawdataToSampleID.pl -m $opath/sample.txt -r $dpath -o $opath > $opath/rawfastq.sh
	else
	    perl {script}/ClassifyRawdataToSampleID.pl -m $opath/sample.txt -r $data/$contract -o $opath > $opath/rawfastq.sh
	fi
    fi
}

function slurmpropress()
{
    echo "#!/bin/bash" > $1
    echo "#SBATCH -J "$2 >>$1
    echo "#SBATCH -p "$batch >>$1
    echo "#SBATCH -e log/"$2".%j.err" >>$1
    echo "#SBATCH -o log/"$2".%j.out" >>$1
    echo "#SBATCH --parsable" >>$1
    echo "#SBATCH -c 4" >>$1
    echo $3
    echo ${@:3} >> $1
    jobid=`sbatch $1`
}

function slurmdepropress()
{
    echo "#!/bin/bash" > $1
    echo "#SBATCH -J "$2 >>$1
    echo "#SBATCH -p "$batch >>$1
    echo "#SBATCH -e log/"$2".%j.err" >>$1
    echo "#SBATCH -o log/"$2".%j.out" >>$1
    echo "#SBATCH --parsable" >>$1
    echo "#SBATCH -c 4" >>$1
    echo "#SBATCH   --dependency=afterok:$3:+5" >>$1
    echo $4
    echo ${@:4} >> $1
    sbatch $1
}

function merge()
{
    awk -F "\t" '{print "cat " $3 ">>1.raw_data/"$1"/"$1"_S1_L001_R1_001.fastq.gz";print "cat " $4 ">>1.raw_data/"$1"/"$1"_S1_L001_R2_001.fastq.gz" }' raw_fastq.txt > merge.sh
    cmd="bash merge.sh"
    slurmpropress merge.slurm merge ${cmd}
}

function run_sc()
{
    echo "in run_sc functions"
    echo $opath
    if [ $cellranger != "null" ];then
        cmd="python "${script}"/run_vdj.V2.py  --sample_info "$opath"/sample_info.txt --data "$opath"/1.raw_data --species "${species}" --partner "$partner" --batch "$batch" --cellranger --immune "$immunetype 
    else
       cmd="python "${script}"/run_vdj.V2.py  --sample_info "$opath"/sample_info.txt --data "$opath"/1.raw_data --species "${species}" --partner "$partner" --batch "$batch" --immune "$immunetype
    fi
   slurmdepropress run_sc.slurm "run_vdj" $jobid $cmd
}

echo $opath
preprocess
rawfastq
merge
echo "run_sc"
run_sc
