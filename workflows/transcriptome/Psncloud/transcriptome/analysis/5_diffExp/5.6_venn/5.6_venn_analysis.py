# -*- coding: UTF-8 -*-
from __future__ import unicode_literals
from sys import argv

import pandas as pd
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import io


import json

#fill 0 1 matrix
def df_to_matrix(data):
    data_list = []
    tmp = []
    for i in data.columns.tolist():
        for j in data[i].tolist():
            tmp.append(j)
    tmp = list(set(tmp))
    tmp.remove('')
    data_list.append({"Gene_ID":tmp})
    for i in data.columns.tolist():
        col_list = ["1" if j in data[i].tolist() else "0" for j in data_list[0]["Gene_ID"]]
        data_list.append({i:col_list})
    return(data_list)

#calculate upset data
def matrix2json(data):
    upset={}
    upset["barSample"]=[]
    upset["barCircle"]=[]
    barcircle={}
    contrast_name=[]
    for i in data:
        for key in i.keys():
            contrast_name.append(key)
    for contrast in contrast_name[1:]:
        contrast_index=contrast_name.index(contrast)
        upset["barSample"].append({"name":contrast,"value":0})
    contrast_num= len(contrast_name)
    for i in data[0].values()[0]:
        val = data[0].values()[0]
        gene_index = val.index(i)
        line = [value[gene_index] for j in data for value in j.values()]
        combn="\t".join(line[1:])
        all_0="\t".join(["0"]*len(line[1:]))
        for contrast in contrast_name:
            contrast_index=contrast_name.index(contrast)
            if line[contrast_index]== "1":
                upset["barSample"][contrast_index-1]["value"]+=1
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
    return(upset)

#dataframe to list
def df_to_list(data):
    if len(data.columns) <= 6:
        ilst = []
        for i in data.columns.tolist():
            ilst.extend(data[i].tolist())
        ilst = list(set(ilst))
        ilst.remove('')
        vl = [{'name': idx, 'data': [i for i in [value for value in data[idx].tolist() if value != '']]} \
             for idx in data.columns.tolist()]
    else: 
        vl = []
    return vl

def main(r=None):

    pandas2ri.activate()
    if r:
        Data = robjects.r.main('')
    else:
        robjects.r.source(argv[2])
        Data = robjects.r.main(argv[1])
    outDir=robjects.r("output")

    if (not Data):
        result_dict = {
            'messages': '该项目只有一个比较组，此章节不能分析',
            'df': '',
        }
        if r:
            return result_dict
        else:
            # write json
            with io.open(argv[3], "w", encoding='utf-8') as result_json:
                result_json.write(json.dumps({"messages": "该项目只有一个比较组，此章节不能分析"}, ensure_ascii=False, indent=2))
        # write tsv
        with open(outDir[0]+"/data.xls", "w") as result_xls:
            result_xls.write(result_dict['df'])

    else:
        data_df = pandas2ri.ri2py(Data[0])
        venn_data = df_to_list(data_df)
        data_list = df_to_matrix(data_df)
        upset = matrix2json(data_list)

        flw_df = pandas2ri.ri2py(Data[1])
        flw_data = [{'sample': i, 'value': int(flw_df['fd'][i])} for i in flw_df.index]
        flw_centr = Data.rx2(3)[0]

        result_dict = {
            'dict': {
                'venn_data': venn_data,
                'flower_data': flw_data,
                'flower_center': flw_centr,
                'barCircle': upset['barCircle'],
                'barSample': upset['barSample'],
            },
            'df': data_df,
        }

        if r:
            return result_dict
        else:
            # write json
            with open(argv[3], "w") as result_json:
                result_json.write(json.dumps(result_dict['dict'], indent=2))
        # write tsv
        with open(outDir[0]+"/data.xls", "w") as result_xls:
            result_dict['df'].to_csv(result_xls, header=True, index=False, sep=b'\t')

if __name__ == '__main__':
    main()
