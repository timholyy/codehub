# -*- coding: utf-8 -*-
from collections import *;
import sys
import json
import re

def main(data_file,outputdir):
    variantionstat={}
    data=open(data_file,'r')
    variantionstat["plot_data"]=defaultdict()
    variantionstat["table_data"]=[]
    var_sum=0
    #next(data)
    for line  in data:
        lines=line.strip().split("\t")
        if (re.match("Genetype", line,)):
            variantionstat["table_data"].append(lines)
            continue
        elif(re.match("Ts/Tv ratio", line)):
            variantionstat["table_data"].append(lines)
            continue
        else:
            variantion=lines[0]
            var_value=lines[1]
            variantionstat["table_data"].append([variantion,int(var_value)])
            if (re.search("/",variantion)):
                var_sum+=int(lines[1])
                variantionstat["plot_data"][variantion]={"num":int(var_value),"percent":""}
            else:
                variantionstat["plot_data"][variantion]={"num":int(var_value),"percent":""}
    
    for k,v in variantionstat["plot_data"].items():
        var_percent=str(round(float(v["num"])/var_sum*100,2))+"%"
        variantionstat["plot_data"][k]["percent"]=var_percent
    out_json=outputdir+"/data.json"
    with open(out_json, "w") as result_json:
        result_json.write(json.dumps(variantionstat, indent=2,sort_keys=True))
    
    

if __name__ == '__main__':
    # load config
    conf = json.load(open(sys.argv[1]))
    variantionstat_file=conf["input"]
    outputdir=conf["output"]
    main(variantionstat_file,outputdir)
    
