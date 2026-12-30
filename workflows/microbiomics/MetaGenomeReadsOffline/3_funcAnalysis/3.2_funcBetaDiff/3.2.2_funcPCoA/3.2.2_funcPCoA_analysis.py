#-*- coding: utf-8 -*-
import os
from sys import argv

import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import numpy as np
import pandas as pd

import json

# sampleid point
def point(data, group, select):
    if data.shape[1] == 4:
        data = select(data, group).iloc[:, 0:3]
    elif data.shape[1] == 3:
        data = select(data, group).iloc[:, 0:2]
    else:
        raise Exception('point data invaild.')
    index = np.array(data.index.tolist()).reshape(len(data.index), 1)
    return np.concatenate([index, np.around(data.values, decimals=6)], axis=1)

def data2matrix(data, group, select,is_scale=False):
    data = data.round(6)
    data.reset_index()
    rownames = data.loc[data['Group'] == group].index.tolist()
    colnames = data.columns.tolist()
    if data.shape[1] == 4:
        data = select(data, group).iloc[:, 0:3]
    elif data.shape[1] == 3:
        data = select(data, group).iloc[:, 0:2]
    else:
        raise Exception('point data invaild.')
    if is_scale:
        matrix = scale(data.values, axis=1).tolist()
    else:
        matrix = data.values.tolist()

    mat = [ matrix[i].insert(0, rownames[i]) for i in range(len(matrix)) ]
    return matrix


def main(outdir=None):
    # pandas2ri.activate()
    if not outdir:
        output_file = argv[3]
        robjects.r.source(argv[2])
        conf = argv[1]
    else:
        output_file = os.path.join(outdir, "funcPCoA_data.json")
        conf = ""

    Data = robjects.r.main(conf)
    if len(Data) == 1:
        msg = Data[0][0]
        data_df = pd.DataFrame()
        result_dict = {
                'messages': "分组的丰度数据存在总和为0的情况，无法绘图。"
           }
        with open(output_file, "w") as result_json:
            result_json.write(json.dumps(result_dict, ensure_ascii=False, indent=2))
     
    else:
        Data = list(map(pandas2ri.ri2py, Data))

        try:
            [center, data, ellipse_1_2, ellipse_1_3, \
            ellipse_2_3, hull_1_2, hull_1_3, hull_2_3, \
            var ] = Data
        except ValueError as e:
            [center, data, ellipse_1_2, hull_1_2, var] = Data
            ellipse_1_3 = ellipse_2_3 = hull_1_3 = hull_2_3 = pd.DataFrame()
    
        ellipse_1_2 = ellipse_1_2.fillna('NaN').round(6)
        ellipse_1_3 = ellipse_1_3.fillna('NaN').round(6)
        ellipse_2_3 = ellipse_2_3.fillna('NaN').round(6)
        hull_1_2 = hull_1_2.fillna('NaN').round(6)
        hull_1_3 = hull_1_3.fillna('NaN').round(6)
        hull_2_3 = hull_2_3.fillna('NaN').round(6)

        var = var['data'].values.tolist()

        groupid = center['Group'].values.tolist()

        select = lambda x, group: x[x['Group'].isin([group])]

        select_pc = lambda x, group, group_info: x[x['Group'].isin([group])].iloc[:, 1:3].values.tolist() if min(group_info)>2 else []

        data_list = []
        group_info = [ select(data, group).shape[0] for group in groupid ]

        for group in groupid:
            data_list.append({
            'group' : group,
            'center' : np.around(select(center, group).iloc[:, 1:4].values, decimals=6).tolist(),
            'data' : data2matrix(data, group, select),
            'line' : {
                'PC1_PC2' : {
                    'ellipse' : select_pc(ellipse_1_2, group, group_info),
                    'hull' : select_pc(hull_1_2, group, group_info)
                },
                'PC1_PC3' : {
                    'ellipse' : select_pc(ellipse_1_3, group, group_info),
                    'hull' : select_pc(hull_1_3, group, group_info)
                },
                'PC2_PC3' : {
                    'ellipse' : select_pc(ellipse_2_3, group, group_info),
                    'hull' : select_pc(hull_2_3, group, group_info)
                }
            }
            })

        data.index.name="ID"
        data = data.round(6).reset_index()
        if data.shape[1] == 5:
            order = ['ID', 'Group', 'Axis.1', 'Axis.2', 'Axis.3']
        elif data.shape[1] == 4:
            order = ['ID', 'Group', 'Axis.1', 'Axis.2']
        else:
            pass

        data = data[order]
        table_data = list(data.values.tolist())
        if data.shape[1] == 5:
            table_data[0] = [ 'ID', 'Group', 'PCo1', 'PCo2', 'PCo3']
        elif data.shape[1] == 4:
            table_data[0] = [ 'ID', 'Group', 'PCo1', 'PCo2' ]
        else:
            pass    

        #table_data = data.to_string().strip().split('\n')
        #table_data = list(map(lambda x: x.split(' '), table_data))
        #table_data = list(map(lambda tbl: [ t for t in tbl if t ], table_data))
        #table_data = [ tbl[:1]+tbl[-1:]+tbl[1:-1] for tbl in table_data ]
        #if data.shape[1] == 4:
        #    table_data[0] = [ 'ID', 'Group', 'PCo1', 'PCo2', 'PCo3' ]
        #elif data.shape[1] == 3:
        #    table_data[0] = [ 'ID', 'Group', 'PCo1', 'PCo2' ]
        #else:
        #    pass
    
        chart_type = 'one'

        if min(group_info) >= 3:
            chart_type = 'two'

        if min(group_info) >= 4:
            chart_type = 'three'

        result_dict = {
            'var' : var,
            'list' : data_list,
            'table_data' : table_data,
            'line_add' : True if min(group_info) >= 2 else False,
            'axis' : True if data.shape[1] == 5 else False,
            'type' : chart_type
        }

        with open(output_file, "w") as result_json:
            result_json.write(json.dumps(result_dict, indent=2))

    
if __name__ == '__main__':
    main()