outdir=$1
cd ${outdir}
awk 'BEGIN{FS=OFS="\t"}NR==FNR{a[$1]=$3;next}{if($1 in a){if($3 ==a[$1]){print $1"\tData_intact"}else{print $1"\tData_Error"}}else{print $1"\tData_Error"}}' Filter/fastq_stat_check/cleandata_info.txt report_tmp/cleandata_info.txt > Filter/fastq_stat_check/Clean_Data_final.check
awk 'BEGIN{FS=OFS="\t"}NR==FNR{a[$1]=$3;next}{if($1 in a){if($3 ==a[$1]){print $1"\tData_intact"}else{print $1"\tData_Error"}}else{print $1"\tData_Error"}}' Filter/fastq_stat_check/rawdata_info.txt report_tmp/rawdata_info.txt > Filter/fastq_stat_check/Raw_Data_final.check

cat Filter/fastq_stat_check/Clean_Data_final.check Filter/fastq_stat_check/Raw_Data_final.check > Filter/fastq_stat_check/Data_final.check

error_data=`less Filter/fastq_stat_check/Data_final.check |grep "Data_Error"|wc -l`
if [ $error_data != 0 ]
then
	echo -e "请检查过滤后的Clean和RawData,具体检查信息请看Filter/fastq_stat_check/Data_final.check,总共有${error_data}数据有问题\n"
	touch ${outdir}/data_check_error
fi

