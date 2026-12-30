
#name=`cat nonTargetReadsStat_default.conf | grep -E '^name' | sed 's/name=//'`
rRNA=$1
#rRNA=`cat nonTargetReadsStat_default.conf | grep -E '^rRNA' | sed 's/rRNA=//'`
RM_HOST=$2
#RM_HOST=`cat nonTargetReadsStat_default.conf | grep -E '^RM_HOST' | sed 's/RM_HOST=//'`
outDIR=$3

summary1_path="../2.1_quality_control/2.1.1_Rawdata_Summary/"

summary2_path="../2.1_quality_control/2.1.2_Fastp/"
#summary2_path=`cat nonTargetReadsStat_default.conf | grep -E '^summary2_path' | sed 's/summary2_path=//'`
summary3_path="../2.1_quality_control/2.1.3_Contaminate_RM/"
#summary3_path=`cat nonTargetReadsStat_default.conf | grep -E '^summary3_path' | sed 's/summary3_path=//'`

if [[ ${rRNA} == 0 && ${RM_HOST} == 1 ]];then
    echo -e "样本名\t目标序列总数\t目标序列占有效序列比例(%)\t目标序列占原始序列比例(%)\t宿主序列占有效序列比例(%)" > $outDIR/targetSummary.tsv
elif [[ ${rRNA} == 1 && ${RM_HOST} == 0 ]];then
    echo -e "样本名\t目标序列总数\t目标序列占有效序列比例(%)\t目标序列占原始序列比例(%)\trRNA序列占有效序列比例(%)" > $outDIR/targetSummary.tsv
elif [[ ${rRNA} == 1 && ${RM_HOST} == 1 ]];then
    echo -e "样本名\t目标序列总数\t目标序列占有效序列比例(%)\t目标序列占原始序列比例(%)\t宿主序列占有效序列比例(%)\trRNA序列占有效序列比例(%)" > $outDIR/targetSummary.tsv
elif [[ ${rRNA} == 0 && ${RM_HOST} == 0 ]];then
    echo -e "未提供宿主或污染物种基因组信息，本步骤跳过" > $outDIR/targetSummary.tsv
    exit 0
#elif [[ ${rRNA} != 0 && ${RM_HOST} != 0 ]];then
#    echo "targetSummary 生成失败 ×"
#    exit 1
fi

division_percent(){ awk -v a=$1 -v b=$2 'BEGIN{printf "%.2f", a/b*100}'; }

for sample in `cut -f1 name`;do  
    if [[ ${rRNA} == 0 && ${RM_HOST} == 1 ]];then
        raw_num=$(sed 1d ${summary1_path}/${sample}_summary1.xls | cut -f2)
        high_num=$(sed 1d ${summary2_path}/${sample}_summary2.xls | cut -f2)
        non_host=$(sed -n '2p' ${summary3_path}/${sample}_summary3.xls | cut -f2)
        host_num=$((high_num - non_host))
        echo -e ${sample}"\t"${non_host}"\t"$(division_percent $non_host $high_num)"\t"$(division_percent $non_host $raw_num)"\t"$(division_percent $host_num $high_num) >> $outDIR/targetSummary.tsv
    elif [[ ${rRNA} == 1 && ${RM_HOST} == 0 ]];then
        raw_num=$(sed 1d ${summary1_path}/${sample}_summary1.xls | cut -f2)
        high_num=$(sed 1d ${summary2_path}/${sample}_summary2.xls | cut -f2)
        non_rRNA=$(sed -n '2p' ${summary3_path}/${sample}_summary3.xls | cut -f2)
        rRNA_num=$((high_num - non_rRNA))
        echo -e ${sample}"\t"${non_rRNA}"\t"$(division_percent $non_rRNA $high_num)"\t"$(division_percent $non_rRNA $raw_num)"\t"$(division_percent $rRNA_num $high_num) >> $outDIR/targetSummary.tsv
    elif [[ ${rRNA} == 1 && ${RM_HOST} == 1 ]];then    
        raw_num=$(sed 1d ${summary1_path}/${sample}_summary1.xls | cut -f2)
        high_num=$(sed 1d ${summary2_path}/${sample}_summary2.xls | cut -f2)
        non_rRNA=$(sed -n '2p' ${summary3_path}/${sample}_summary3.xls | cut -f2)
        non_host=$(sed -n '2p' ${summary3_path}/${sample}_summary3.xls | cut -f3)
        rRNA_num=$((high_num - non_rRNA))
        host_num=$((non_rRNA - non_host))
        echo -e ${sample}"\t"${non_host}"\t"$(division_percent $non_host $high_num)"\t"$(division_percent $non_host $raw_num)"\t"$(division_percent $host_num $high_num)"\t"$(division_percent $rRNA_num $high_num) >> $outDIR/targetSummary.tsv
    fi
done
