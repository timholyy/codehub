from sys import argv

import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import numpy as np

import json

# sampleid point
def point(data, group, select):
    data = select(data, group).iloc[:, 0:3]
    index = np.array(data.index.tolist()).reshape(len(data.index), 1)
    return np.concatenate([index, np.around(data.values, decimals=6)], axis=1)


def main(r=None):

    pandas2ri.activate()
    
    if r:
        Data = robjects.r.main('')
    else:
        robjects.r.source('4.1_pcoa_analysis.R')

        Data = robjects.r.main(argv[1])

    Data = list(map(pandas2ri.ri2py, Data))
    
    [center, data, ellipse_1_2, ellipse_1_3, \
        ellipse_2_3, hull_1_2, hull_1_3, hull_2_3, \
        var ] = Data
    
    var = var['data'].values.tolist()
    
    groupid = center['Group'].values.tolist()
    
    select = lambda x, group: x[x['Group'].isin([group])]
    
    select_pc = lambda x, group: np.around(x[x['Group'].isin([group])].iloc[:, 1:3].values, decimals=6).tolist()
    
    data_list = []
    
    for group in groupid:
        data_list.append({
            'group' : group,
            'center' : np.around(select(center, group).iloc[:, 1:4].values, decimals=6).tolist(),
            'data' : point(data, group, select).tolist(),
            'line' : {
                'PC1_PC2' : {
                    'ellipse' : select_pc(ellipse_1_2, group),
                    'hull' : select_pc(hull_1_2, group)
                },
                'PC1_PC3' : {
                    'ellipse' : select_pc(ellipse_1_3, group),
                    'hull' : select_pc(hull_1_3, group)
                },
                'PC2_PC3' : {
                    'ellipse' : select_pc(ellipse_2_3, group),
                    'hull' : select_pc(hull_2_3, group)
                }
            }
        })
    
    result_dict = {
        'var' : var,
        'list' : data_list
    }

    if r:
        return result_dict
    else:
        # write json
        with open("output/data.json", "w") as result_json:
            result_json.write(json.dumps(result_dict, indent=2))

    
if __name__ == '__main__':
    main()
