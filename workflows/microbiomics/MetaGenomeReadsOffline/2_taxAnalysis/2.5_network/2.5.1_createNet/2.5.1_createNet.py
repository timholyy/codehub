# -*- coding:utf8 -*-

from sys import argv

import pandas as pd
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
from rpy2.robjects.vectors import StrVector

import json
import re

def make_chart_dict(data, nodeCount, rmt):
    chartData = [[round(data['tested.threshold'][i], 3), round(data['chi.sq'][i], 3)] for i in data.index.tolist()]
    p = re.compile("^P=")
    lineValue = [{'name': i, 'value': round(data[i][1], 3)} for i in filter(p.match, data.columns.tolist())]
    chart_dict = {'lineValue': lineValue, 'chartData': chartData, 'nodeCount': nodeCount, 'threshold': rmt}
    return chart_dict

def main(r=None):

    pandas2ri.activate()
    
    if r:
        Data = robjects.r.main('')
    else:
        robjects.r.source(argv[2])

        Data = robjects.r.main(argv[1])
    
    encoded = Data.rx2(2)[0]
    node_count = Data.rx2(3)[0]
    rmt = Data.rx2(4)[0]
    
    if type(Data[0]) == StrVector:
        chart_dict = {
            'messages': Data.rx2(1)[0], 
            'lineValue': [], 
            'chartData': [], 
            'nodeCount': 0}
    else:
        chart_data = pandas2ri.ri2py(Data[0])
        chart_dict = make_chart_dict(chart_data, node_count, rmt)
    
    result_dict = {'chart_dict': chart_dict, 'encoded': encoded}

    
    if r:
        return result_dict
    else:
        conf = open(argv[1])
        for line in conf:
            if re.search(r"outdir",line.strip()):
                outdir=line.strip().split("\"")[1]

        # write json
        with open(outdir + "/data.json", "w") as result_json:
            result_json.write(json.dumps(result_dict['chart_dict'], indent=2, ensure_ascii=False))
        
        with open(outdir + "/data.bin", "w") as result_rdata:
            result_rdata.write(result_dict['encoded'])
        
        '''
        if err != '': 
            p = re.compile("(^.*/)(?!.*\1)")
            err_log_file = 'err.log'
            if re.match(p, argv[4]): err_log_file = re.match(p, argv[4]).group() + err_log_file
            with open(err_log_file, "w") as err_log:
                err_log.write(err)
        '''

if __name__ == '__main__':
    main()
