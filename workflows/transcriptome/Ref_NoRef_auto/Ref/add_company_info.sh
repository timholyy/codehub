info_json=$1
report_dir=$2

if [ $# != 2 ] ; then
        echo ""
        echo "USAGE: sh $0 info.json report_dir"
                echo "USAGE: sh $0 /PERSONALBIO/work/transcriptome/Datum/DATA/Auto_Filter/TPA202202651/info.json report_dir"
        echo ""
        exit 1;
fi

company_name=`less ${info_json} |grep "company_name"|sed 's/.*"company_name": "//'|sed 's/",$//'`
date_info=`date +%Y/%m/%d`
sed -i 's/^项目名称:/项目名称:真核有参转录组测序/' ${report_dir}/report/static/js/tables.js
sed -i "s#^委托单位:#委托单位:${company_name}#"  ${report_dir}/report/static/js/tables.js
sed -i "s#^制定日期:#制定日期:${date_info}#"     ${report_dir}/report/static/js/tables.js
