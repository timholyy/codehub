# -*- coding: utf-8 -*-
from collections import *;
import sys
import json
import re

def main(data_file,output_dir):
    snp={}
    snp["plot_data"]={"categories":[],"type_plot":[{"name":"Homo","data":[]},{"name":"Hete","data":[]}]}
    snp_data=open(data_file,'r')
    #next(data)
    for line  in snp_data:
        if (re.match("Sample", line,)):
            continue
        else:
            lines=line.strip().split("\t")
            sample=lines[0]
            Homo=int(lines[1])
            Hete=int(lines[2])    
            snp["plot_data"]["categories"].append(sample)
            snp["plot_data"]["type_plot"][0]["data"].append(Homo)
            snp["plot_data"]["type_plot"][1]["data"].append(Hete)
    out_json=output_dir+"/data.json"
    with open(out_json, "w") as result_json:
        result_json.write(json.dumps(snp, indent=2,sort_keys=True))
    
    

if __name__ == '__main__':
    # load config
    conf = json.load(open(sys.argv[1]))
    indel_file=conf["input"]
    output_dir=conf["output"]
    main(indel_file,output_dir)
    
