#-*- coding: utf-8 -*-

import sys
sys.path.append("mdiv-diversity/5_comparison/5.7_randomforest")
from sys import argv
import os.path

import pandas as pd
import json
import biom
import re
from sklearn.metrics import accuracy_score
from sklearn.preprocessing import scale
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri

try:
    import taxRF_utils
    print("load by offline")
except:
    print("load by online")
# from utils.q2table import filter_features, filter_samples
# from utils.q2rf import nested_cross_validation, _plot_accuracy

#filter_pattern = "^unclassified"

def data2matrix(data, is_scale=False):
    rownames = data.index.tolist()
    colnames = data.columns.tolist()
    
    if is_scale:
        matrix = scale(data.values, axis=1).tolist()
    else:
        matrix = data.values.tolist()
    
    # add rownames
    mat = [ matrix[i].insert(0, rownames[i]) for i in range(len(matrix)) ]

    # add colnames
    colnames.insert(0, "#ID")
    matrix.insert(0, colnames)

    return matrix
    
def data2list(data):
    rownames = data.index.tolist()
    data = data.reset_index()
    data.index = data.iloc[:,0].values.tolist()
    
    data.columns = ["name", "value"]

    return [ data.to_dict(orient="index")[sp] for sp in rownames ]

def main(conf, map_d):
    pms = map_d.iloc[:, 1].value_counts().min()
    pms = 10 if pms > 10 else pms
    # 需要考虑 5 是否合理
    fm = pms * 5
    samples = map_d.index.tolist()
    # make sure min_samples in group >= 3
    pcv = map_d.iloc[:, 1].value_counts().max()
    if pcv - 2 >= 10:
        pcv = 10
    elif pcv - 2 >= 5:
        pcv = 5
    else:
        pcv -= 2
    
    input_file = conf["database"] + "_" + conf["level"] + "_" +conf["abundance"] + ".tsv"
    data = pd.read_csv(os.path.join(conf["indir"], input_file), sep="\t",index_col=0)
    #data = data.replace(0,"NAN")
    data.index.name="#ID" 
    if "description" in data.columns:
        data = data.drop(["description"],axis =1)

    global filter_pattern
    data2 = data 
    if conf["Normalization"]:
        #data = data[ data["Taxon"].apply(lambda x: False if re.match(filter_pattern, x) else True) ]
        #taxon_info = data[['Taxon']]
        #data = data.drop(['Taxon'],axis=1)
        ##PPM=x*1000000/sum(x)
        colmax = max(data.apply(lambda x : sum(x),axis=0))
        data = data.apply(lambda x : (x/sum(x))*colmax,axis=0)
        #data = pd.concat([taxon_info,data],axis=1)

    data = data.reset_index()
    data2 = data2.reset_index()
    data = data[ data["#ID"].duplicated() == False ]
    data2 = data2[ data2["#ID"].duplicated() == False ]
    #print(data.iloc[:,1:].columns.tolist()) 
    table = biom.Table(data.iloc[:,1:].values, data.iloc[:, 0].values.tolist(), data.iloc[:,1:].columns.tolist())
    #print(table.head(10))
    table = taxRF_utils.filter_samples(table, metadata=samples)
    #print(table.head(10))
    table = taxRF_utils.filter_features(table, min_frequency=fm)
        
    data.index = data.iloc[:,0].values.tolist()
    data2.index = data2.iloc[:,0].values.tolist()
    data = data.loc[:, samples]
    data2 = data2.loc[:, samples]    
    # randomforest
    #print(table.head(10))
    #print(map_d.head(10))
    prediction, importances, probabilities = taxRF_utils.nested_cross_validation(table, map_d, pcv, 666, 1, 100, "RandomForestClassifier", stratify=True, parameter_tuning=False, classification=False, scoring=accuracy_score, missing_samples="error")
    
    prediction = prediction.astype(str)
    pred = taxRF_utils._plot_accuracy(".", prediction, map_d.iloc[:, 1])

    pred["Overall Accuracy"][-3]=pred["Overall Accuracy"][-3].round(4)
    pred["Overall Accuracy"][-2]=pred["Overall Accuracy"][-2].round(4)
    pred["Overall Accuracy"][-1]=pred["Overall Accuracy"][-1].round(4)

    pred = pred.replace(pd.np.inf, "Infinity")
        
    name = importances.iloc[:conf["TopN"], :].index.tolist()
    data = data.loc[name, :]
    data2 = data2.loc[name, :]
    data.columns = map_d.iloc[:,0].values.tolist()
    data = data.round(4)
    data2.columns = map_d.iloc[:,0].values.tolist()
    data2 = data2.round(4)
    if conf["group"]:
        groupid = pd.unique(map_d.iloc[:,1]).tolist()
        sampleid = map_d[ map_d.iloc[:,1] == groupid[0] ].iloc[:,0].values.tolist()
        
        temp = data2.loc[:, sampleid].mean(1)
        for i in range(1, len(groupid)):
            sampleid = map_d[ map_d.iloc[:,1] == groupid[i] ].iloc[:,0].values.tolist()
            temp = pd.concat([temp, data.loc[:, sampleid].mean(1)], axis=1)
        
        temp.columns = groupid
        data2 = temp
    data2 = data2.fillna(0)
    #data = data.replace(0,"NAN")
    result_dict = {
        "matrix" : data2matrix(data2, True),
        "histogramData" : data2list(importances.iloc[:conf["TopN"], :]),
        "topn" : data2matrix(data2),
        "pred" : data2matrix(pred)
    }
    funpath = conf['outdir']+'/'+conf['database']+'_'+conf['level']
    if conf['level'] == "(sub)Family":
        funpath = conf['outdir']+'/'+conf['database']+'_sub_Family'
    os.system('mkdir -p '+funpath)
    with open(funpath + "/data.json", "w") as result_json:
        result_json.write(json.dumps(result_dict, indent=2))
    robjects.r.source(argv[2])
    dd = robjects.r.main(argv[3])
if __name__ == '__main__':
    # load config
    conf = json.load(open(argv[1]))
    if not conf["mapdir"]:
        conf["mapdir"] = conf["indir"]

    map_d = pd.read_csv(os.path.join(conf['mapdir'] + "/" + conf['map']), sep='\t', index_col=0)
    main(conf, map_d)
