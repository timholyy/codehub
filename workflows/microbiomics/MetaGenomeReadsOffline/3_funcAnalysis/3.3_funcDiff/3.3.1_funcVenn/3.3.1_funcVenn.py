#-*- coding: utf-8 -*-
import os
from sys import argv

import pandas as pd
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import re
import json

def df_to_list(data):
    if len(data.columns) <= 6: 
        vl = [{'name': idx, 'data': [value for value in data[idx].to_list() if value != '']} \
             for idx in data.columns.to_list()]
    else: 
        vl = []
    return vl

def main(outdir=None):
    pandas2ri.activate()
    if not outdir:
        conf = argv[1]
        robjects.r.source(argv[2])
        with open(conf) as f:
            for line in f:
                if re.search(r"outdir",line.strip()):
                    outdir=line.strip().split("\"")[1]
    else:
        conf = ""
        
    Data = robjects.r.main(conf)
    if len(Data) == 1:
        msg = Data[0][0]
        data_df = pd.DataFrame()
        result_dict = {
            'dict': {
                'messages': "丰度数据存在总和为0的样本，无法绘图。"
           },
            'df': data_df
        }
        # write json
        with open(outdir + "/data.json", "w") as result_json:
        #with open('data.json', "w") as result_json:
            result_json.write(json.dumps(result_dict['dict'], ensure_ascii=False, indent=2))
        # write tsv
        #with open(argv[4], "w") as result_tsv:
        with open(outdir + '/data.tsv', "w") as result_tsv:
            result_dict['df'].to_csv(result_tsv, header=True, index=False, sep='\t')
        
    else: 
        data_df = pandas2ri.ri2py(Data[0])
        venn_data = df_to_list(data_df)
    
        flw_df = pandas2ri.ri2py(Data[1])
        flw_data = [{'sample': i, 'value': int(flw_df['fd'][i])} for i in flw_df.index]
    
        flw_centr = Data.rx2(3)[0]
    
        result_dict = {
            'dict': {
                'venn_data': venn_data,
                'flower_data': flw_data,
                'flower_center': int(flw_centr)
            }, 
    	    'df': data_df
        } 
    
        # write json
        with open(outdir + "/data.json", "w") as result_json:
        #with open('data.json', "w") as result_json:
            result_json.write(json.dumps(result_dict['dict'], indent=2))
        # write tsv
        #with open(argv[4], "w") as result_tsv:
        with open(outdir + '/data.tsv', "w") as result_tsv:
            result_dict['df'].to_csv(result_tsv, header=True, index=False, sep='\t')


if __name__ == '__main__':
    main()
