#coding:utf-8
from sys import argv
import re
import pandas as pd
import json

file = argv[1]
Path = argv[2]
raw_fastq = pd.read_table(file, header=None)
sample_list = raw_fastq[0]
data_dict={}
data_dict['plot_data']=[]
for sample in sample_list[1:]:
    sample_file = Path + "/" + sample + "_Per_base_sequence_quality"
    list_tmp=[]

    f=open(sample_file,'r')
    
    for line in f.readlines():
        listA = (line.strip("\n")).split('\t')
        dict_tmp2={
            "position":listA[0],
            "matrix":[listA[6],listA[4],listA[2],listA[3],listA[5]],
            "line":listA[1]
        }
        list_tmp.append(dict_tmp2)
    dict_tmp1={
        sample:list_tmp
    }
    data_dict['plot_data'].append(dict_tmp1)

with open(argv[3], "w") as result_json:
        result_json.write(json.dumps(data_dict,indent=2))

