
from sys import argv
import pandas as pd
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import json

import warnings
warnings.filterwarnings("ignore")
# Median line
def line(data):
    mat = []
    
    for i in range(len(data)):
        mat.append([i+1, data[i][2]])
        
    return mat
# richness +- 2*sd
def arange(data):
    data_list = data.values.tolist()
    reshape = lambda x:[x[0], x[1]-2*x[2], x[1]+2*x[2]]
    return [ reshape(l) for l in data_list ]

# data format: [Min, 1st Qu, Median, 3rd Qu, Max]
def boxplot(data):
    # insert 0 line for highcharts
    data.insert(0, [0]*6)
    
    return [ l[:3]+l[4:] for l in data ]
# data format: [Min, 1st Qu, Median, Mean, 3rd Qu, Max]    
def parse(data):
    mat = []
    clean = lambda x:float(x[x.find(':')+1:].strip())
    
    for i in range(0, len(data), 6):
        mat.append(list(map(clean, data[i:i+6])))
        
    return mat
def main(r=None):

    pandas2ri.activate()
    
    if r:
        Data = robjects.r.main('')
    else:
        robjects.r.source(argv[2])

        Data = robjects.r.main(argv[1])

    Data = list(map(pandas2ri.ri2py, Data))

    Data[1] = parse(Data[1])
    result_dict = {
        'line_data' : line(Data[1]),
        'arange_data' : arange(Data[0]),
        'boxplot_data' : boxplot(Data[1])
    }
    
    if r:
        return result_dict
    else:
        # write json
        with open(argv[3], "w") as result_json:
            result_json.write(json.dumps(result_dict, indent=2))

    
if __name__ == '__main__':
    main()


