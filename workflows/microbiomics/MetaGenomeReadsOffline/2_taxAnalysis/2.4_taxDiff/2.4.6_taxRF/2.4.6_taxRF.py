import sys
#sys.path.append("mdiv-diversity/5_comparison/5.7_randomforest")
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

import warnings
warnings.filterwarnings('ignore')

try:
    import taxRF_utils
    print("load by offline")
except:
    print("load by online")
# from utils.q2table import filter_features, filter_samples
# from utils.q2rf import nested_cross_validation, _plot_accuracy

filter_pattern = "^[Uu]nclassified"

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
    
    
    #if conf["abundance"] == "PPM" : PPM=x*1000000/sum(x) 
    #    input_file = "taxa_table_" + conf["level"] + "_RC.tsv"
    #    data = pd.read_csv(conf["indir"] + "/" + input_file), sep="\t")
    #    data = data.drop(conf["level"],axis=1)
    #    taxon_info = data[['taxonomy']]
    #    data = data.drop(['taxonomy'],axis=1)
	
	#taxon_info = data[['Taxon']]
        #data = data.drop(['Taxon'],axis=1)
        ## PPM=x*1000000/sum(x)
    #    data = data.apply(lambda x : x*1000000/sum(x),axis=0)
    #    data = pd.concat([taxon_info,data],axis=1)
        
    #else:
        #data = pd.read_csv(os.path.join(conf["indir"], conf[conf["level"]]), sep="\t") 
    input_file = "taxa_table_" + conf["level"] + "_" + conf["abundance"] +".tsv"
    data = pd.read_csv(os.path.join(conf["indir"], input_file), sep="\t")
    	
    data = data.drop(conf["level"],axis=1)
    taxon_info = data[['taxonomy']]
    data = data.drop(['taxonomy'],axis=1)
    data = pd.concat([taxon_info,data],axis=1)
	
    data = data.replace({'taxonomy' : '.*;._'}, {'taxonomy' : ''}, regex=True)
    global filter_pattern
    
    if conf["delUnanno"]:
        data = data[ data["taxonomy"].apply(lambda x: False if re.match(filter_pattern, x) else True) ]

    data = data[ data["taxonomy"].duplicated() == False ]
     
    table = biom.Table(data.iloc[:,1:].values, data.iloc[:, 0].values.tolist(), data.iloc[:,1:].columns.tolist())
    table = taxRF_utils.filter_samples(table, metadata=samples)
    table = taxRF_utils.filter_features(table, min_frequency=fm)
        
    data.index = data.iloc[:,0].values.tolist()
    data = data.loc[:, samples]
        
    # randomforest
    prediction, importances, probabilities = taxRF_utils.nested_cross_validation(table, map_d, pcv, 666, 1, 100, "RandomForestClassifier", stratify=True, parameter_tuning=False, classification=False, scoring=accuracy_score, missing_samples="error")
    
    prediction = prediction.astype(str)

    pred = taxRF_utils._plot_accuracy(".", prediction, map_d.iloc[:, 1])

    pred["Overall Accuracy"][-3]=pred["Overall Accuracy"][-3].round(4)
    pred["Overall Accuracy"][-2]=pred["Overall Accuracy"][-2].round(4)
    pred["Overall Accuracy"][-1]=pred["Overall Accuracy"][-1].round(4)

    pred = pred.replace(pd.np.inf, "Infinity")
    name = importances.iloc[:conf["TopN"], :].index.tolist()
    data = data.loc[name, :]
    data.columns = map_d.iloc[:,0].values.tolist()
    data = data.round(4)
    
    if conf["group"]:
        groupid = pd.unique(map_d.iloc[:,1]).tolist()
        sampleid = map_d[ map_d.iloc[:,1] == groupid[0] ].iloc[:,0].values.tolist()
        
        temp = data.loc[:, sampleid].mean(1)
        for i in range(1, len(groupid)):
            sampleid = map_d[ map_d.iloc[:,1] == groupid[i] ].iloc[:,0].values.tolist()
            temp = pd.concat([temp, data.loc[:, sampleid].mean(1)], axis=1)
        
        temp.columns = groupid
        data = temp
    result_dict = {
        "matrix" : data2matrix(data, True),
        "histogramData" : data2list(importances.iloc[:conf["TopN"], :]),
        "topn" : data2matrix(data),
        "pred" : data2matrix(pred)
    }
    
    with open(conf["outdir"] + "/data.json", "w") as result_json:
        result_json.write(json.dumps(result_dict, indent=2))
    robjects.r.source(argv[2])
    dd = robjects.r.main(argv[3])
if __name__ == '__main__':
    # load config
    conf = json.load(open(argv[1]))
    if not conf["mapdir"]:
        conf['mapdir'] = conf['indir']
    map_d = pd.read_csv(conf['mapdir'] + "/" + conf['map'], sep='\t', index_col=0)
    main(conf, map_d)
