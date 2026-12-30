#!/usr/bin/env bash
# author: qingxin xiao
# contact: xiaoqx@personalbio.cn
# update: 2022.7.4
# set -e

help_func(){
    echo "*************************************"
    echo "Usage:"
    echo "bash QC_report.sh [-t] [-g]"
    echo "*************************************"
    echo "Description:"
    echo "-t, report of metatranscriptome"
    echo "-g, with host"
    exit 1
}

rRNA=0
RM_HOST=0
# params
while getopts 'hHtg' OPT; do
    case $OPT in
        t) rRNA=1;;
        g) RM_HOST=1;;
        h|H) help_func;;
        ?) help_func;;
    esac
done

place=$(echo `pwd` |cut -f2 -d"/")
if [ $place == "PERSONALBIO" ];
then
      if [ `whoami | grep -c "^[a-z]"` -gt 0 ];then 
        echo "南京HPC" ;
        report=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/src/dataQC/report/
        unzip=unzip
        activate=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/bin/activate
        metadenovo_v2=/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/envs/metadenovo_v2
        user=`pwd | sed "s/.*\/Mb\///g; s/\/.*//g"`
        if [ $user == "m01" ]; then employee_num="PB120120310";
        elif [ $user == "m02" ]; then employee_num="PB120191475";
        elif [ $user == "m03" ]; then employee_num="P20150099";
        elif [ $user == "m05" ]; then employee_num="PB120160817";
        elif [ $user == "m06" ]; then employee_num="PB120160827";
        elif [ $user == "m07" ]; then employee_num="PB320191345";
        elif [ $user == "m08" ]; then employee_num="PB120191474";
        elif [ $user == "m09" ]; then employee_num="PB120191496";
        else
        employee_num="PB120160874";
        fi
    else
        echo "上海HPC" ;
        report=/PERSONALBIO/Work/Rd/Rd01/Project/MetaDenovo_V1/src/dataQC/report
        unzip=unzip
        activate=/PERSONALBIO/Publicsoftware/miniconda2/bin/activate
        metadenovo_v2=/PERSONALBIO/Work/Rd/Rd01/.conda/envs/metadenovo_v2
        user=`pwd | sed "s/.*\/Mb\///g; s/\/.*//g"`
        if [ $user == "Mb01" ]; then employee_num="PB120120310";
        elif [ $user == "Mb02" ]; then employee_num="PB120191475";
        elif [ $user == "Mb03" ]; then employee_num="P20150099";
        elif [ $user == "Mb05" ]; then employee_num="PB120160817";
        elif [ $user == "Mb06" ]; then employee_num="PB120160827";
        elif [ $user == "Mb07" ]; then employee_num="PB320191345";
        elif [ $user == "Mb08" ]; then employee_num="PB120191474";
        elif [ $user == "Mb09" ]; then employee_num="PB120191496";
        else
        employee_num="PB120160874";
        fi
     fi
elif [ $place == "Business" ];
then
    report=/Business/psn_company/Work/Mb/Mb03/project/MetaDenovo_V1/src/dataQC/report
    unzip=/Business/psn_company/Publicsoftware/PKG/miniconda3/envs/r-3.3/bin/unzip
    activate=/Business/psn_company/mb03/local/miniconda3/bin/activate
    metadenovo_v2=/Business/psn_company/mb03/local/miniconda3/envs/metadenovo_v2
    user=`pwd | sed "s/.*\/Work\/Mb\///g; s/\/.*//g"`
    if [ $user == "Mb01" ]; then employee_num="PB120120310"; 
    elif [ $user == "Mb02" ]; then employee_num="PB120191475"; 
    elif [ $user == "Mb03" ]; then employee_num="P20150099"; 
    elif [ $user == "Mb05" ]; then employee_num="PB120160817"; 
    elif [ $user == "Mb06" ]; then employee_num="PB120160827"; 
    elif [ $user == "Mb07" ]; then employee_num="PB320191345"; 
    elif [ $user == "Mb08" ]; then employee_num="PB120191474"; 
    elif [ $user == "Mb09" ]; then employee_num="PB120191496"; 
    else
    employee_num="PB120160874"; 
    fi
else
    echo "无法判断你是在南京还是在上海集群"
    exit 1
fi

cp -r ${report}/md/1.*.md  ./              # 报告模板
cp -r ${report}/table ./                   # 存放报告表格                    
cp -r ${report}/img ./                     # 存放报告图片
cp -r ${report}/static ./                  # css 配置文件

## 取第一个样本的结果图展示即可
sample1=`cut -f1 name | head -n1`
echo sample1=$sample1
rstDIR=../2.1_quality_control/2.1.2_Fastp/
cp ${rstDIR}/${sample1}_qc.png  img/单碱基平均质量分布图.png
cp ${rstDIR}/${sample1}_base.png  img/各碱基含量分布图.png
cp ${rstDIR}/${sample1}_error.png  img/序列碱基质量分布图.png
## ----------- 项目基本信息表: general.txt ------------- ##
gen_general_table(){
    # 宏基因组rRNA=0
    # 宏转录组rRNA=1 
    rRNA=$1

    contract_id=$(pwd | awk -F "/" "{print \$(NF-2)}")
    project_id=$(pwd | awk -F "/" "{print \$(NF-1)}")
    num_samples=`cat name | wc -l `
    time=`date '+%Y-%m-%d'`

    sed -i "s/YFnj2019803/$contract_id/; \
        s/MbPL202006215/$project_id/; \
        s/72/$num_samples/; \
        s/PB120160817/$employee_num/; \
        s/2020-06-18/$time/" table/general.txt

    if [[ "$rRNA" == 1 ]];then
        sed -i "s/微生物宏基因组学研究/微生物宏转录组学研究/" table/general.txt
    fi

    ## --------------- 测序基本信息表 ----------------- ##
    echo -e "样本名\t插入片段文库\t测序平台\t测序模式" > table/测序基本信息表.txt
    for sample in `cut -f1 name`;
    do
        echo -e $sample"\tPE\tIlumina NovaSeq\tPaired-end, 2×150 bp" >> table/测序基本信息表.txt
    done
}

division_percent(){ awk -v a=$1 -v b=$2 'BEGIN{printf "%.2f", a/b*100}'; }

gen_summary_table(){
    # 宏基因组rRNA=0
    # 宏转录组rRNA=1 
    rRNA=$1
    ## ---------------- 原始数据统计表 summary1 ---------------- ##
    summary1_path="../2.1_quality_control/2.1.1_Rawdata_Summary"

    echo -e "样本名\t测得Reads总数\t测得碱基总数(bp)\tN (%)\tGC (%)\tQ20 (%)\tQ30 (%)" > table/测序数据统计表.txt
    for sample in `cut -f1 name`;
    do
        echo -e `sed 1d ${summary1_path}/${sample}_summary1.xls` | tr " " "\t" >> table/测序数据统计表.txt
    done

    ## ------------- 有效序列数据统计表.txt/目标数据统计表 summary2 + summary3 ------------- ##
    ### 宏基因组 不去宿主   rRNA = 0 && RM_HOST = 0
    ### 宏基因组 去宿主     rRNA = 0 && RM_HOST = 2
    ### 宏转录组 不去宿主   rRNA = 1 && RM_HOST = 2
    ### 宏转录组 去宿主     rRNA = 1 && RM_HOST = 3
    summary2_path="../2.1_quality_control/2.1.2_Fastp/"
    summary3_path="../2.1_quality_control/2.1.3_Contaminate_RM/"

    RM_HOST=0
    rRNA=${rRNA:=0}
    if [[ -f ${summary3_path}/${sample1}_summary3.xls ]];then
        RM_HOST=$(awk -F '\t' '{print NF}' ${summary3_path}/${sample1}_summary3.xls | head -n1)
    fi

    echo rRNA=${rRNA}
    echo RM_HOST=$RM_HOST
            
    echo -e "样本名\t有效序列总数\t有效序列占比(%)\t有效序列碱基总数(bp)\t有效序列碱基数占比(%)" > table/有效序列数据统计表.txt

    if [[ ${rRNA} == 0 && ${RM_HOST} == 2 ]];then
        echo -e "样本名\t目标序列总数\t目标序列占有效序列比例(%)\t目标序列占原始序列比例(%)\t宿主序列占有效序列比例(%)" > table/目标序列数据统计表.txt
    elif [[ ${rRNA} == 1 && ${RM_HOST} == 2 ]];then
        echo -e "样本名\t目标序列总数\t目标序列占有效序列比例(%)\t目标序列占原始序列比例(%)\trRNA序列占有效序列比例(%)" > table/目标序列数据统计表.txt
    elif [[ ${rRNA} == 1 && ${RM_HOST} == 3 ]];then
        echo -e "样本名\t目标序列总数\t目标序列占有效序列比例(%)\t目标序列占原始序列比例(%)\t宿主序列占有效序列比例(%)\trRNA序列占有效序列比例(%)" > table/目标序列数据统计表.txt
    elif [[ ${rRNA} != 0 && ${RM_HOST} != 0 ]];then
        echo "目标序列数据统计表 生成失败 ×"
        exit 1
    fi

    for sample in `cut -f1 name`;
    do
        echo -e `sed 1d  ${summary2_path}/${sample}_summary2.xls` | tr " " "\t" >> table/有效序列数据统计表.txt
        if [[ ${rRNA} == 0 && ${RM_HOST} == 2 ]];then
            raw_num=$(sed 1d ${summary1_path}/${sample}_summary1.xls | cut -f2)
            high_num=$(sed 1d ${summary2_path}/${sample}_summary2.xls | cut -f2)
            non_host=$(sed -n '2p' ${summary3_path}/${sample}_summary3.xls | cut -f2)
            host_num=$((high_num - non_host))
            echo -e ${sample}"\t"${non_host}"\t"$(division_percent $non_host $high_num)"\t"$(division_percent $non_host $raw_num)"\t"$(division_percent $host_num $high_num) >> table/目标序列数据统计表.txt
        elif [[ ${rRNA} == 1 && ${RM_HOST} == 2 ]];then
            raw_num=$(sed 1d ${summary1_path}/${sample}_summary1.xls | cut -f2)
            high_num=$(sed 1d ${summary2_path}/${sample}_summary2.xls | cut -f2)
            non_rRNA=$(sed -n '2p' ${summary3_path}/${sample}_summary3.xls | cut -f2)
            rRNA_num=$((high_num - non_rRNA))
            echo -e ${sample}"\t"${non_rRNA}"\t"$(division_percent $non_rRNA $high_num)"\t"$(division_percent $non_rRNA $raw_num)"\t"$(division_percent $rRNA_num $high_num) >> table/目标序列数据统计表.txt
        elif [[ ${rRNA} == 1 && ${RM_HOST} == 3 ]];then    
            raw_num=$(sed 1d ${summary1_path}/${sample}_summary1.xls | cut -f2)
            high_num=$(sed 1d ${summary2_path}/${sample}_summary2.xls | cut -f2)
            non_rRNA=$(sed -n '2p' ${summary3_path}/${sample}_summary3.xls | cut -f2)
            non_host=$(sed -n '2p' ${summary3_path}/${sample}_summary3.xls | cut -f3)
            rRNA_num=$((high_num - non_rRNA))
            host_num=$((non_rRNA - non_host))
            echo -e ${sample}"\t"${non_host}"\t"$(division_percent $non_host $high_num)"\t"$(division_percent $non_host $raw_num)"\t"$(division_percent $host_num $high_num)"\t"$(division_percent $rRNA_num $high_num) >> table/目标序列数据统计表.txt
        fi
    done
}

{  
    # main 
    if [[ ${rRNA} == 0 && ${RM_HOST} == 0 ]];then
        ## 宏基因组 无宿主
        gen_general_table
        gen_summary_table
        cat 1.原始数据质量控制.md > 原始数据质量控制.md
    elif [[ ${rRNA} == 0 && ${RM_HOST} != 0 ]];then
        ## 宏基因组 有宿主
        gen_general_table
        gen_summary_table
        cat 1.原始数据质量控制.md 1.去宿主.md > 原始数据质量控制.md
    elif [[ ${rRNA} != 0 && ${RM_HOST} == 0 ]];then
        ## 宏转录组 无宿主
        gen_general_table 1
        gen_summary_table 1
        cat 1.原始数据质量控制.md 1.去核糖体RNA.md > 原始数据质量控制.md
    elif [[ ${rRNA} != 0 && ${RM_HOST} != 0 ]];then
        ## 宏转录组 有宿主
        gen_general_table 1
        gen_summary_table 1
        cat 1.原始数据质量控制.md 1.去核糖体RNA和宿主.md > 原始数据质量控制.md
    fi

    ## 生成html报告
    # chmod +x ${report}/md2html.py
    source deactivate 2>/dev/null
    source $activate $metadenovo_v2
    python ${report}/md2html.py 原始数据质量控制.md > QC_report.html

} && [[ -s QC_report.html ]] && { rm -rf report *.md name ; } \
  || { echo "${sample} summary3.1 failed" && exit 1; } 
