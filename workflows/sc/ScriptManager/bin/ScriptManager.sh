if [ -z $1 ]; then
    echo "Usage: $0 categoryName-scriptName"
	exit
fi

arr=(${1//-/ })
cmd="/home/R03/ScriptManager_test/bin/jq-linux64 '[\""${arr[0]}"\", \""${arr[1]}"\", ."${arr[0]}"."${arr[1]}".mainScriptName]|join(\"/\")' /home/R03/ScriptManager_test/cfg/scripts.json"
#cmd=${/home/R03/ScriptManager_test/bin/jq-linux64 '["${arr[0]}", "${arr[1]}", ."${arr[0]}"."${arr[1]}".mainScriptName]|join("/")' /home/R03/ScriptManager_test/cfg/scripts.json}
#/home/R03/ScriptManager_test/bin/jq-linux64 '["${arr[0]}", "${arr[1]}", ."${arr[0]}"."${arr[1]}".mainScriptName]|join("/")' /home/R03/ScriptManager_test/cfg/scripts.json
echo $cmd
scriptPath=`$cmd`
echo $scriptPath
