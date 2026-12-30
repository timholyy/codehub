# -*- coding: utf-8 -*-

from sys import argv,exit

import glob
import re
import pandas as pd
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri

import json


def goEnrichment(online=None,diff="",):
    pass

def pandaDf2dict(matrix):
    colnames = matrix.columns.tolist()
    result=dict()
    for col in range(0,len(colnames)):
        result[colnames[col]]= matrix.iloc[:,col].tolist() 
    return result

def main(r=None):

    pandas2ri.activate()
    
    if  r is None:
        robjects.r.source(argv[2])
        robjects.r.source(argv[1])
        
    
    diffStatDir=robjects.r("dIn")

    diffFiles= glob.glob(diffStatDir[0]+"/*xls")
    try:
        diffFiles.remove(diffStatDir[0]+"/DEG_stat.xls")
    except:
        pass

    result_dict=dict()
    for diff in diffFiles:
        match=re.search(r'([^\/]+_vs_[^\/]+)\.\w+\.xls',diff)
        diffgroup=match.group(1)
        Data=robjects.r.main(diff,diffgroup)
        Data=pandas2ri.ri2py(Data)
        enrichment=pandas2ri.ri2py(Data[0])
        result_dict[diffgroup]=pandaDf2dict(enrichment)

    if r:
        # 把结果集合直接返回给celery
        return result_dict
    else:    
        # write json
        with open(argv[3], "w") as result_json:
            result_json.write(json.dumps(result_dict, indent=2))
    exit(1)

if __name__ == '__main__':
    main()
