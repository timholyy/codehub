dOut=$1
cat ${dOut}/*.summary| sed  '/Sample/d'|sed 's/.fastq_stat\t/\t/'|awk 'BEGIN{FS=OFS="\t"}{print $1,$2,$3,$12,$6,$11,$13}'> ${dOut}/rawdata_info.txt
cat ${dOut}/*.summary| sed  '/Sample/d'|sed 's/.fastq_stat\t/\t/'|awk 'BEGIN{FS=OFS="\t"}{print $1,$14,$15,$26,$27}'> ${dOut}/cleandata_info.txt

#awk 'BEGIN{FS=OFS="\t"}NR==FNR{a[$1]=$3;next}{if($1 in a){if($3 ==a[$1]){print $1"\tData_intact"}else{print $1"\tData_Error"}}else{print $1"\tData_Error"}}' Filter/Stat/cleandata_info.txt report_tmp/cleandata_info.txt > Filter/Stat/Data_final.check
