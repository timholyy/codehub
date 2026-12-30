# -*- coding: utf-8 -*-

from Bio.Phylo.BaseTree import Clade
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import pandas as pd

import json
from sys import argv

count = 0

def tree2json(tree):
    global count
    count += 1
    
    if tree.is_terminal():
       	# return { "name" : [ tree.name if tree.name else "[{}]".format(tree.comment) ] }
        # 原来的方法在django（python3）中会产生bytes的字段，在json序列化时报错
        # 加上.decode() 后转成unicode类型可以解决。
        return { "name" : [ tree.name.decode() if tree.name else "[{}]".format(tree.comment) ] }
    
    tree_json =	{
        "name" : [ "node"+str(count) ],
        "children" : [
            tree2json(tree.clades[0]),
            tree2json(tree.clades[1])
        ]
    }
    
    return tree_json

def newick2json(tree):
    tree_dict = None
    
    if tree:
        left_subtree = tree.clades[0]
        right_subtree = tree.clades[1]

        left_subtree_dict = {
            "name" : "left_subtree", 
            "children" : [{ "name" : left_subtree.name.decode() }]
        } if left_subtree.is_terminal() else tree2json(left_subtree)
        
        right_subtree_dict = {
            "name" : "right_subtree", 
            "children" : [{ "name" : right_subtree.name.decode() }]
        } if right_subtree.is_terminal() else tree2json(right_subtree)
        
        tree_dict = {
            "name" : "all", 
            "children" : [ left_subtree_dict, right_subtree_dict ] 
        }
    # tree_json = json.dumps(tree_dict, indent=2)
    
    return tree_dict
    
#def data2matrix(data,rowlnames,colnames):
def data2matrix(data):   
    colnames = data.columns.tolist()
    rownames = data.index.tolist()
    #rownames = rowlnames.tolist()
    #colnames = colnames.tolist()

    matrix = data.values.tolist()
    # rownames = list(map(lambda x:x.replace(" ", "_"), rownames))
    # add rownames
    mat = [ matrix[i].insert(0, rownames[i]) for i in range(len(matrix)) ]

    # add colnames
    colnames.insert(0, "sample")
    matrix.insert(0, colnames)

    return matrix


def data2list(data):
    matrix = data.values.tolist()
    
    group_info = []
    
    sample_list = [ matrix[0][0], ]
    group = matrix[0][1]
    
    for row in matrix[1:]:
        [sample_id, group_id] = row
        if group_id == group:
            sample_list.append(sample_id)
        else:
            group_info.append({
                "data" : sample_list,
                "group" : group
            })
            sample_list = [ sample_id, ]
            group = group_id
    group_info.append({
        "data" : sample_list,
        "group" : group
    })
    
    return group_info

def build_tree(hclust_data):
    merge = hclust_data[0]
    name = hclust_data[3]
    
    tree = []
    
    build_leaf_clade = lambda x: Clade(name=name[abs(x)-1])
    build_noleaf_clade = lambda x: Clade(clades=x)
    
    # parse hclust merge data
    for i, j in merge:
        if i < 0 and j < 0:
            tree.append(
                build_noleaf_clade([
                    build_leaf_clade(i), 
                    build_leaf_clade(j)
                ])
            )
        elif i > 0 and j < 0:
            tree.append(build_noleaf_clade([tree[i-1], build_leaf_clade(j)]))
        elif i < 0 and j > 0:
            tree.append(build_noleaf_clade([build_leaf_clade(i), tree[j-1]]))
        else:
            tree.append(build_noleaf_clade([tree[i-1], tree[j-1]]))
    
    return tree[-1]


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

    
    # read data
    data = pandas2ri.ri2py(Data[0])
    group_data = pandas2ri.ri2py(Data[3])
    rownames = pandas2ri.ri2py(Data[6])
    colnames = pandas2ri.ri2py(Data[7])
    cor_data = pandas2ri.ri2py(Data[4])
    cor_colnames = pandas2ri.ri2py(Data[9])
    cor_rownames = pandas2ri.ri2py(Data[8])
    data=pd.DataFrame(data,columns=colnames,index=rownames)
    cor_data=pd.DataFrame(cor_data,columns=cor_colnames,index=cor_rownames)
    
    # read tree (hclustData --> std::string)
    try:
        row_tree = build_tree(list(map(pandas2ri.ri2py, Data[1])))
    except NotImplementedError as e:
        row_tree = ""
    try:
        col_tree = build_tree(list(map(pandas2ri.ri2py, Data[2])))
    except NotImplementedError as e:
        col_tree = ""
    row_tree_dict = newick2json(row_tree)
    col_tree_dict = newick2json(col_tree)

    group_order = pandas2ri.ri2py(Data[5])
    # build dict
    result_dict = {
        #"matrix" : data2matrix(data,rownames,colnames),
        "matrix" : data2matrix(data),
        "cor" : data2matrix(cor_data),
        "rowJSON" : row_tree_dict,
        "colJSON" : col_tree_dict,
     #   "topn" : data2matrix(topn_data),
        "group" : data2list(group_data),
        "grouporder" : group_order.tolist()
    }

    # r参数存在时，为celery调用
    if r:
        # 把结果集合直接返回给celery
        return result_dict
    else:    
        # write json
        with open(argv[3], "w") as result_json:
            result_json.write(json.dumps(result_dict, indent=2))
        
if __name__ == "__main__":
    main()
