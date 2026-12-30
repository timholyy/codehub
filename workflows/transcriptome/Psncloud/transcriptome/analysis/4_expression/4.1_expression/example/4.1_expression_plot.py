# -*- coding: utf-8 -*-
import pandas as pd
import numpy as np
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
from sys import argv
from collections import *;
import json


def filter_sample(matrix_file,map_file,outputdir):
    filter_matrix=outputdir+"/filter_matrix.xls"
    f_matrix=pd.read_table(matrix_file, sep='\t',header=0)
    f_map=open(map_file,'r')
    map_sample=['Gene_ID']
    for line in f_map:
        if line.strip().startswith("Sample"):continue
        lines=line.strip().split("\t")
        map_sample.append(lines[1])
    f_matrix=f_matrix[map_sample]
    f_matrix.to_csv(filter_matrix, index=False,sep="\t")
def filter_matrix2json(outputdir):
    filter_matrix=outputdir+"/filter_matrix.xls"

    matrix_file=open(filter_matrix,'r')
    upset={}
    upset["barSample"]=[]
    upset["barCircle"]=[]
    barcircle={}
    sample_name= next(matrix_file).strip().split("\t")[1:]
    for sample in sample_name:
        sample_index=sample_name.index(sample)
        upset["barSample"].append({"name":sample,"value":0})
    sample_num= len(sample_name)
    for line in matrix_file:
        lines=line.strip().split("\t")
        gene=lines[0]
        combn="\t".join(lines[1:])
        all_0="\t".join(["0"]*len(lines[1:]))
        for sample in sample_name:
            sample_index=sample_name.index(sample) +1
            if lines[sample_index]== "1":
                upset["barSample"][sample_index-1]["value"]+=1
        if combn != all_0:
            if combn in barcircle.keys():
                barcircle[combn]+=1
            else:
                barcircle[combn]=1
        else:
            continue
    for key,value in sorted(barcircle.items(), key = lambda kv:(kv[1], kv[0]),reverse=True)[:30]:
        values=key.split("\t")
        upset["barCircle"].append({"value":value,"circle":[int(i) for i in values]})
    data_json=outputdir + "/data.json"
    with open(data_json, "w") as result_json:
        result_json.write(json.dumps(upset,indent=2,sort_keys=True ))

def main(matrix_file,map_file,outputdir):
    filter_sample(matrix_file,map_file,outputdir) ######选择样品
    filter_matrix2json(outputdir)       #######根据选择的样品生成对应的json



if __name__ == '__main__':
     # load config
    conf = json.load(open(argv[1]))
    matrix_file=conf["input"]
    map_file=conf["map"]
    outputdir=conf["output"]
    main(matrix_file,map_file,outputdir)
