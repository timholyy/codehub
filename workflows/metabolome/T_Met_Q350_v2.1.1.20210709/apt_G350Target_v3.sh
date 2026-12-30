#!/bin/bash

#set -e
# Q350靶向代谢，请使用type=t模式
while getopts "f:t:rs:m:c:x:p:n:a" opt;do
	case $opt in
		f)
			prefix=$OPTARG
			;;
		t)
			cutoff=$OPTARG
			;;
		r)
			paired=1
			;;
		s)
			species=$OPTARG
			;;
		m)
			norm=$OPTARG
			;;
		c)
			scale=$OPTARG
			;;
		x)
			axisR2X=$OPTARG
			;;
		p)
			nthread=$OPTARG
			;;
		n)
			noenrich=1
			;;
		a)
			types=$OPTARG
			;;
		\?)
			echo "Invalid option: -$OPTARG"
			;;
	esac
done	

program_path=`dirname $0`

ori_path=`pwd`

#### Check ####
if [ ! $species ];then
	echo "Please check your species again"
	exit 1
fi

if [ ! $cutoff ];then
	cutoff=0.6
fi

echo "apt_Q350Target.sh -f $prefix -s $species -m $norm -c $scale -x $axisR2X -p $noenrich -t $cutoff" > command.txt

####data_filter####
#Rscript /database/metabolome/code_Version2/get_newname.R ${ori_path}
#####data_filter####
#Rscript /database/metabolome/code_Version2/Analyzer_Clean/Meta_filter.R ${ori_path} $cutoff

#### MVDA ####
if [ ! $norm ];then
	norm="sum"
fi
if [ ! $scale ];then
	scale="par"
fi
if [ ! $axisR2X ];then
	axisR2X=0
fi
if [ ! $nthread ];then
	nthread=20
fi

Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/arrangefile11v3.R ${ori_path}



if [ ! -e success.MVDA.ok ];then
	Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/G3_MVDA_v4.3.R ${ori_path} "t" $norm $scale $axisR2X $nthread
	#Rscript /database/metabolome/code_Version2/MVDA/MVDA_v4.0.R ${ori_path} "t" $norm $scale $axisR2X $nthread "p
	touch success.MVDA.ok
fi

#### R2Q2 ####
if [ ! -e success.R2Q2.ok ];then
Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/R2Q2-target.R ${ori_path}/统计分析
	touch success.R2Q2.ok
fi

#### Extract ####
if [ ! -e success.Extract.ok ];then
	if [ ! $paired ];then
		Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/G3_Non_target_auto_v3.R ${ori_path} 0 $types
		touch success.Extract.ok
	else
		Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/G3_Non_target_auto_v3.R ${ori_path} 1 $types
		touch success.Extract.ok
	fi
fi

###pie plot ####
Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/2.pie.R ${ori_path}

###FC plot ####
Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/3.FCplot2.R ${ori_path}

#### CLUSTER ####
Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/norm_cluster_v2.R $ori_path

#### Cor&network #### 
Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/Cor_network_v3.R $ori_path

#### Volcano ####
Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/volcano_plot_v2.R $ori_path
 
#### KEGG ####
echo $noenrich
if [ ! -e success.kegg.ok ];then
	if [ ! $noenrich ];then
		bash /database/metabolome/T_Met_Q350_v2.1.1.20210709/kegg_meta_v2.sh -s $species
		if [ "$?" -ne 0 ]; then  #$?检查上个程序是否运行成功
			echo "Error : KEGG is failed and exit, please try it again !!!"
			exit 1
		else
			touch success.kegg.ok
		fi
	else
		bash /database/metabolome/T_Met_Q350_v2.1.1.20210709/kegg_meta_v2.sh -s $species -n
		if [ "$?" -ne 0 ]; then
			echo "Error : KEGG is failed and exit, please try it again !!!"
			exit 1
		else
			touch success.kegg.ok
		fi
	fi
fi

cd $ori_path

source /home/zylu/miniconda3/bin/activate
Rscript /database/metabolome/T_Met_Q350_v2.1.1.20210709/local_kegg_map_v3cpd.R ${ori_path} $species 
conda deactivate


#审核后线下出报告
#python3 /data/user/zhenyu.lu/Report_box/MetaReport//MetaReport.py -i $ori_path  -t qt
