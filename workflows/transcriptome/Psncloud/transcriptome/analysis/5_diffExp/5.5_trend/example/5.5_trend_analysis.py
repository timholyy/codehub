# -*- coding: utf-8 -*-

from Bio.Phylo.BaseTree import Clade
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri

import json
from sys import argv
from collections import *;

# main函数要改造成通用的模式
# 增加参数 r， 为celery调用时输入的robject，已经包含R运行环境（conf等）
def main(r=None):

    pandas2ri.activate()
    
    # r参数存在时，为celery调用
    if r:
        # read R data
        # 调用r环境里的main函数，参数为""，没有conf文件
        Data = robjects.r.main("")
    else:
        robjects.r.source(argv[2])
        # read R data
        Data = robjects.r.main(argv[1])
    #cluster_file=open("output/cluster.xls",'r')
    cluster_result= pandas2ri.ri2py(Data[0])
    result_cluster={}
    result_cluster["scatter_plot"]=defaultdict(dict)
    result_cluster["broken_line"]=defaultdict(dict)
    broken_line_result=cluster_result.groupby("cluster").mean().T.to_dict()
    #result_cluster["broken_line"]=cluster_result.groupby("cluster").mean().T.to_dict()
    cluster_file=cluster_result.to_csv(sep="\t",index=False).split("\n")[:-1]
    samples=cluster_file[0].strip().split("\t")[2:]
    #samples=next(cluster_file).strip().split("\t")[2:]
    for cluster in sorted(broken_line_result.keys()):
        for sample in sorted(broken_line_result[cluster].keys()):
            result_cluster["broken_line"][cluster][sample]=broken_line_result[cluster][sample]
        
    total_samples=len(samples)
    for line in cluster_file[1:]:
        lines=line.strip().split("\t")
        cluster=lines[0]
        for sample in sorted(samples):
            i=samples.index(sample)
            if  cluster in result_cluster["scatter_plot"].keys():
                cluster_value=lines[i+2]
                result_cluster["scatter_plot"][cluster][sample].append(cluster_value)
            else:
                result_cluster["scatter_plot"][cluster]=defaultdict(list)
                cluster_value=lines[i+2]
                result_cluster["scatter_plot"][cluster][sample].append(cluster_value)
    if r:
        return  result_cluster
    else:
        outputdir= pandas2ri.ri2py(Data[1])
        data_json=outputdir[0] +"data.json"
        with open(data_json, "w") as result_json:
            result_json.write(json.dumps(result_cluster, indent=2,sort_keys=True))
            
        
if __name__ == "__main__":
    main()


