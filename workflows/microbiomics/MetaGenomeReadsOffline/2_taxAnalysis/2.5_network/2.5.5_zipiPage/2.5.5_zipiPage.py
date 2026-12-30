from sys import argv

import pandas as pd
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
from rpy2.robjects.vectors import StrVector
import re
import json


def df_to_list(data):
    data = data[['id', 'Zi', 'Pi', 'module']]
    ls = data.values.tolist()
    ls.insert(0, data.columns.tolist())
    return ls

def df_to_dict(data):
    data = data[['color', 'Zi', 'Pi', 'p.size', 'id']]
    data.columns = ['group', 'zi_value', 'pi_value', 'size', 'id']
    dct = data.to_dict('records')
    #for i in dct: 
    #    if i['group']=='Others': del i['group']
    return dct

def main(r=None):

    pandas2ri.activate()
    
    if r:
        Data = robjects.r.main('')
    else:
        robjects.r.source(argv[2])

        Data = robjects.r.main(argv[1])
    
    if type(Data) == StrVector:
        result_dict = {
            'messages': Data.rx2(1)[0], 
            'plot_data': [], 
            'table_data': [], 
            'line': [], 
            'words': []
        }
    else:
        Data = pandas2ri.ri2py(Data).sort_values('sum', ascending=False)
        result_dict = {
            'plot_data': df_to_dict(Data), 
            'table_data': df_to_list(Data), 
            'line': [0.62, 2.5], 
            'words': ["Module hubs","Network hubs","Peripherals","Connectors"]
        }
    
    if r:
        return result_dict
    else:
        
        conf = open(argv[1])
        for line in conf:
            if re.search(r"outdir",line.strip()):
                outdir=line.strip().split("\"")[1]

        # write json
        with open(outdir + "/data.json", "w") as result_json:
            result_json.write(json.dumps(result_dict, indent=2, ensure_ascii=False))

if __name__ == '__main__':
    main()
