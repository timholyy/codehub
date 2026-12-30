#!/bin/bash
#set fileencoding=utf-8
#set -e
while getopts "t:r" opt;do
	case $opt in
		t)
			type=$OPTARG
			;;
		r)
			paired=1
			;;
		\?)
			echo "Invalid option: -$OPTARG"
			;;
	esac
done	
#program_path=`dirname $0`
ori_path=`pwd`

#####1.Lipid_abso_quantitative####shenxia
source /home/zylu/miniconda3/bin/activate
Rscript /database/metabolome/Lipid_abso_v3.1.1.1.20210416/1.lipid_absolute_quanshenv2.R ${ori_path}
#conda deactivate
#####2.Lipid_abso_preprocess####
Rscript /database/metabolome/Lipid_abso_v3.1.1.1.20210416/2.Lipid_abso_preprocessv2.R ${ori_path}

conda deactivate
####2.MVDA ####
Rscript /database/metabolome/Lipid_abso_v3.1.1.1.20210416/MVDA_v3.1.R ${ori_path} "l" "none" "par" 0 40
####3.R2Q2-out####
Rscript /database/metabolome/Lipid_abso_v3.1.1.1.20210416/3.R2Q2-out.R ${ori_path}/统计分析
####4.Lipid_abso_Difference_Analysis#
	if [ ! $paired ];then
		Rscript /database/metabolome/Lipid_abso_v3.1.1.1.20210416/4.Difference_Analysisv2.R ${ori_path} 0 $type
	else
		Rscript  /database/metabolome/Lipid_abso_v3.1.1.1.20210416/4.Difference_Analysisv2.R ${ori_path} 1 $type
	fi
####5.Lipid_abso_analysis.R#
Rscript /database/metabolome/Lipid_abso_v3.1.1.1.20210416/5.Lipid_abso_analysis.R ${ori_path} $type
source ~zylu/miniconda3/bin/activate
Rscript /database/metabolome/Lipid_abso_v3.1.1.1.20210416/venn_and_timeanalysis.R ${ori_path}
conda deactivate
