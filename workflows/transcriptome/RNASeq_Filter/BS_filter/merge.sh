dOut=$1
cat ${dOut}/*.summary| sed  '/Sample/d'|awk 'BEGIN{FS=OFS="\t"}{print $1,$2,$3,$12,$6,$11,$13}'> ${dOut}/rawdata_info.txt
cat ${dOut}/*.summary| sed  '/Sample/d'|awk 'BEGIN{FS=OFS="\t"}{print $1,$14,$15,$26,$27}'> ${dOut}/cleandata_info.txt
