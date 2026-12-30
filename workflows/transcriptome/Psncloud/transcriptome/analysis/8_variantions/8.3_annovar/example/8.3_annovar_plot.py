# -*- coding: utf-8 -*-
from collections import *;
import sys
import json
import re

def main(data_file,outputdir):
    annovar={}
    data=open(data_file,'r')
    annovar["plot_data"]={"pie_plot":[],"bar_plot":[]}
    annovar["table_data"]=[]
    for line  in data:
        if (re.match("Type|Sum", line,)):
            annovar["table_data"].append(line.strip().split("\t"))
            continue
        else:
            lines=line.strip().split("\t")
            annovar["table_data"].append([lines[0],int(lines[1]),float(lines[2])])
            func=lines[0]
            func_value=int(lines[1])
            annovar["plot_data"]["pie_plot"].append({"name":func,"y":func_value})
            annovar["plot_data"]["bar_plot"].append([func,func_value])
    out_json=outputdir+"/data.json"
    with open(out_json, "w") as result_json:
        result_json.write(json.dumps(annovar, indent=2,sort_keys=True))
    
    

if __name__ == '__main__':
    # load config
    conf = json.load(open(sys.argv[1]))
    func_element=conf["input"]
    outputdir=conf["output"]
    main(func_element,outputdir)
    
