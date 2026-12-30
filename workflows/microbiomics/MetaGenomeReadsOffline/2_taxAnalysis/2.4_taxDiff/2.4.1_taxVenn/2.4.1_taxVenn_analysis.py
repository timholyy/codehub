import os
from sys import argv

import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import re
import json

def df_to_list(data):
    if len(data.columns) <= 6: 
        #ilst = []
        #for i in data.columns.to_list():
        #    ilst.extend(data[i].to_list())
        #ilst = list(set(ilst))
        #if "" in ilst:
        #    ilst.remove('')
        #idct = dict((ilst[i], 'x' + str(i)) for i in range(0, len(ilst)))
        vl = [{'name': idx, 'data': [value for value in data[idx].to_list() if value != '']} \
             for idx in data.columns.to_list()]
    else: 
        vl = []
    return vl


def main(outdir=None):
    # pandas2ri.activate()
    if not outdir:
        conf = open(argv[1])
        for line in conf:
            if re.search(r"outdir",line.strip()):
                outdir=line.strip().split("\"")[1]
        robjects.r.source(argv[2])
        conf = argv[1]
    else:
        conf = ""

    Data = robjects.r.main(conf)
    data_df = pandas2ri.ri2py(Data[0])  # ri2py to rpy2py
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
    
    with open(outdir +'/data.json', "w") as result_json:
        result_json.write(json.dumps(result_dict['dict'], indent=2))
    with open(outdir +'/data.tsv', "w") as result_tsv:
        result_dict['df'].to_csv(result_tsv, header=True, index=False, sep='\t')


if __name__ == '__main__':
    main()

