from sys import argv

import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import json
import warnings
warnings.filterwarnings("ignore")

# rank abundance line
def line(data, group):
    sampleid = data.columns.tolist()
    group = group.values

    mat = []
    max_sample = []
    
    for i in range(len(sampleid)):
        sample_data = data[sampleid[i]].dropna(axis=0)
        sample_data = sample_data[sample_data >= 0]
        max_sample.append(sample_data.shape[0])
        mat.append({
            'name' : sampleid[i],
            'group' : group[i][0] if len(sampleid) == len(group) else sampleid[i],
            'data' : sample_data.values.tolist()
        })
        
    return mat, max(max_sample)
    
def main(r=None):

    pandas2ri.activate()
    
    if r:
        Data = robjects.r.main('')
    else:
        robjects.r.source(argv[2])

        Data = robjects.r.main(argv[1])

    Data = list(map(pandas2ri.ri2py, Data))
    
    plot_data, max_sample = line(Data[0], Data[1])
    
    result_dict = {
        'plot_data' : plot_data,
        'max_sample' : max_sample
    }
    
    if r:
        return result_dict
    else:
        # write json
        with open(argv[3], "w") as result_json:
            result_json.write(json.dumps(result_dict, indent=2))

    
if __name__ == '__main__':
    main()
