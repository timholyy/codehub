from sys import argv

import pandas as pd
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
from rpy2.robjects.vectors import StrVector
import re
import json


def df_to_list(data):
    data = data.fillna("NaN")
    ls = data.values.tolist()
    ls.insert(0, data.columns.tolist())
    return ls

def main(r=None):

    pandas2ri.activate()
    
    if r:
        Data = robjects.r.main('')
    else:
        robjects.r.source(argv[2])

        Data = robjects.r.main(argv[1])

    if type(Data[0]) == StrVector:
        result_dict = {
            'messages': Data.rx2(1)[0], 
            'network_topo': [], 
            'subnetwork_topo': [], 
            'node_topo': []
        }
    else:
        Data = list(map(pandas2ri.ri2py, Data))
        result_dict = {
            'network_topo': df_to_list(Data[0]), 
            'subnetwork_topo': df_to_list(Data[1]), 
            'node_topo': df_to_list(Data[2])
        }
    
    if r:
        return result_dict
    else:
        # write json
        conf = open(argv[1])
        for line in conf:
            if re.search(r"outdir",line.strip()):
                outdir=line.strip().split("\"")[1]

        with open(outdir + "/data.json", "w") as result_json:
            result_json.write(json.dumps(result_dict, indent=2, ensure_ascii=False))

if __name__ == '__main__':
    main()
