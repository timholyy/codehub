# -*- coding: utf-8 -*-
from collections import *;
import sys
import json
import re

def main(snp_file,mutation_file,output_dir):
    snp={"distr_plot":{},"categories":[],"type_plot":[{"name":"Homo","data":[]},{"name":"Hete","data":[]}]}
    snp_data=open(snp_file,'r')
    mutation_data=open(mutation_file,'r')
    #next(data)
    for line  in snp_data:
        if (re.match("Sample", line,)):
            continue
        else:
            lines=line.strip().split("\t")
            sample=lines[0]
            Homo=int(lines[1])
            Hete=int(lines[2])    
            snp["categories"].append(sample)
            snp["type_plot"][0]["data"].append(Homo)
            snp["type_plot"][1]["data"].append(Hete)
    for line  in mutation_data:
        if (re.match("Sample", line,)):
            mutation_type=line.strip().split("\t")
            type_num=len(mutation_type)
        else:
            lines=line.strip().split("\t")
            mutation_sum=sum(map(lambda x:int(x),lines[1:]))
            sample=lines[0]
            snp["distr_plot"][sample]={}
            for mut_type in range(1,type_num):
                snp["distr_plot"][sample][mutation_type[mut_type]]={}
                snp["distr_plot"][sample][mutation_type[mut_type]]["num"]=int(lines[mut_type])
                type_per=str(round(float(lines[mut_type])/mutation_sum*100,2))+"%"
                snp["distr_plot"][sample][mutation_type[mut_type]]["percent"]=type_per

    data_json=output_dir+"/data.json"
    with open(data_json, "w") as result_json:
        result_json.write(json.dumps(snp, indent=2,sort_keys=True))
    
    

if __name__ == '__main__':
    # load config
    conf = json.load(open(sys.argv[1]))
    snp_file=conf["snp"]
    mutation_file=conf["mutation"]
    output_dir=conf["output"]
    main(snp_file,mutation_file,output_dir)
    
