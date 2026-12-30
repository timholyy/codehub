# -*- coding: utf-8 -*-

from sys import argv

import numpy as np
import glob
import re
import pandas as pd
import json
from collections import defaultdict

diffRegulateColumn=8
noDiffTag="Nodiff"
upTag="Up Regulation"
downTag="Down Regulation"



def pandaDf2dict(matrix):

    result=dict()
    result["categories"]=matrix.index.tolist()
    result["value"]=list()
    result["value"].append({"name":"down","data":matrix.Down.tolist()})
    result["value"].append({"name":"up","data":matrix.Up.tolist()})
    return result

def loadTF(tf):
    readfile=open(tf,"r")
    gene2tf=dict()
    for line in readfile:
        if line.startswith("Gene_ID"): 
            continue
        line_array=line.strip().split("\t")
        gene2tf[line_array[0]]=line_array
    readfile.close()
    return(gene2tf)



def main(conf):
    dIn=conf["dIn"]
    dOut=conf["dOut"]
    allTF=conf["allTF"]
    diffFiles= glob.glob(dIn+"/*xls")
    try:
        diffFiles.remove(dIn+"/all.TF.xls")
    except:
        pass

    gene2tf=loadTF(tf=allTF)

    stat_dict=dict()
    for diff in diffFiles:
        match=re.search(r'([^\/]+_vs_[^\/]+)\.\w+\.xls',diff)
        diffgroup=match.group(1)
        stat_dict[diffgroup]=dict()
        DFL=open(diff,"r")
        file_head=DFL.readline().strip().split("\t")
        regulation_col=file_head.index("Regulation")
        wfile=open(dOut+"/"+diffgroup+".TF.deg.xls","w")
        wfile.write("Gene_ID\tSymbol\tFamily\tDescription\tRegulation\n")
        up_stat={}
        down_stat={}
        diff_stat={}
        for line in DFL:
            line_array=line.strip().split("\t")
            if not gene2tf.has_key(line_array[0]) :
                continue
            up_stat.setdefault(gene2tf.get(line_array[0])[2],0)
            down_stat.setdefault(gene2tf.get(line_array[0])[2],0)
            diff_stat.setdefault(gene2tf.get(line_array[0])[2],0)
            regulation_type=line_array[regulation_col]
            #统计tf家族的
            if regulation_type == noDiffTag :
                continue
            if regulation_type == upTag :
                up_stat[gene2tf.get(line_array[0])[2]]+=1

            if regulation_type == downTag :
                down_stat[gene2tf.get(line_array[0])[2]]+=1

            diff_stat[gene2tf.get(line_array[0])[2]]+=1
            newtf=gene2tf.get(line_array[0])[:]
            newtf.append(regulation_type)
            wfile.write("\t".join(newtf)+"\n")
        DFL.close()
        wfile.close()
        stat_dict[diffgroup]["Up"]=up_stat
        stat_dict[diffgroup]["Down"]=down_stat
        stat_dict[diffgroup]["diff"]=diff_stat
        

    result_dict=dict()
    for group in stat_dict.keys():
        diff_stat=stat_dict[group]
        #为了按照diff降序排列，先将字典转成df，
        stat_array=[]
        df_index=[]
        for sub in diff_stat["diff"].keys():
            if diff_stat["diff"][sub] < 1:
                continue
            stat_array.append([stat_dict[group]["Up"].get(sub, 0),stat_dict[group]["Down"].get(sub, 0),stat_dict[group]["diff"].get(sub,0)])
            df_index.append(sub)
        try:
            data=np.array(stat_array)
            df=pd.DataFrame(data,columns=["Up","Down","Total"],index=df_index)
            sort_df=df.sort_values("Total",ascending=False)
            sort_df.to_csv(dOut+"/"+group+".TF.deg.stat.xls",sep="\t",index_label="family")
            result_dict[group]=pandaDf2dict(sort_df)
        except ValueError:
            result_dict[group]={"value": [{"data": [0], "name": "down"}, 
      {"data": [0], "name": "up"}], 
    "categories": ["NA"]}
            with open(dOut+"/"+group+".TF.deg.stat.xls","w") as out:
                out.write("family\tUp\tDown\tTotal")

    if "celery" in argv[0]:
        # 把结果集合直接返回给celery
        return result_dict
    else:    
        # write json
        with open(argv[2], "w") as result_json:
            result_json.write(json.dumps( result_dict, indent=2))


if __name__ == '__main__':
    # load conf
    conf = json.load(open(argv[1]))
    main(conf)

