#!/bin/bash
#docker run --rm --volume=/tmp:/tmp harbor252.aptbiotech.com:9001/yun3/yun3:v4 java -cp /opt/app/yun3.jar com.apt.yun3.App $1 prod
#docker run --rm --volume=/tmp:/tmp harbor252.aptbiotech.com:9001/yun3/yun3:v4.2 java -cp /opt/app/yun3.jar com.apt.yun3.App $1 prod loginUrl
docker run --rm --volume=/tmp:/tmp yun3-upload:v4 java -cp /opt/app/yun3.jar com.apt.yun3.App $1 prod loginUrl

FILE="/tmp/"$1
echo $FILE
if [ ! -f "$FILE" ]; then
    echo "$FILE does not exist."
    exit 1
fi

USERIDINFO=`cat $FILE`
echo $USERIDINFO

USERID="$(echo $USERIDINFO | cut -d' ' -f1)"
#echo $USERID
echo "USERID: $USERID"

PROJECT="$(echo $USERIDINFO | cut -d' ' -f2)"
#echo $PROJECT
echo "projectNumber: $PROJECT"



NEWDIR="/cloud/analyse/report/"$USERID"/"
filecheck=$(ssh root@101.133.131.230 tree -N -L 3 $NEWDIR)
echo "$filecheck"

DATA='{"project":"'$PROJECT'"}'
echo $DATA

#curl -H 'Content-Type: application/json' -d "$DATA" 'https://cloud-user-service.aptbiotech.com/api/pub/ncc/project/detail'

