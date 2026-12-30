#!/bin/bash
# docker run --rm --volume=/tmp:/tmp harbor252.aptbiotech.com:9001/yun3/yun3:v4 java -cp /opt/app/yun3.jar com.apt.yun3.App $1 dev  # 测试环境
#docker run --rm --volume=/tmp:/tmp harbor252.aptbiotech.com:9001/yun3/yun3:v4.2 java -cp /opt/app/yun3.jar com.apt.yun3.App $1 prod # 生产环境
docker run --rm --volume=/tmp:/tmp yun3-upload:v4 java -cp /opt/app/yun3.jar com.apt.yun3.App $1 prod # 生产环境
FILE="/tmp/"$1
echo $FILE
if [ ! -f "$FILE" ]; then
    echo "$FILE does not exist."
    exit 1
fi

USERIDINFO=`cat $FILE`
echo $USERIDINFO

USERID="$(echo $USERIDINFO | cut -d' ' -f1)"
echo $USERID

PROJECT="$(echo $USERIDINFO | cut -d' ' -f2)"
echo $PROJECT

SRC=$3
echo $SRC
DST="root@101.133.131.230:/cloud/analyse/report/"$USERID"/"$2
echo $DST
NEWDIR="/cloud/analyse/report/"$USERID"/"$2

echo "mkdir: $NEWDIR"
ssh -o StrictHostKeyChecking=no root@101.133.131.230 "mkdir -p $NEWDIR"

scp -o StrictHostKeyChecking=no  -r $SRC $DST
if [ $? -ne 0 ]; then
   echo "scp failed"
   exit 1
fi

echo "scp succeed, 通知云三发送邮件"
DATA='{"project":"'$PROJECT'"}'
echo $DATA

curl -H 'Content-Type: application/json' -d "$DATA" 'https://cloud-user-service.aptbiotech.com/api/pub/ncc/project/detail'


