# -*- coding: utf-8 -*-
"""
Spyder Editor

This is a temporary script file.
"""
from sys import argv
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import pandas as pd, pickle
from cStringIO import StringIO
import json
import re
import os

import warnings
warnings.filterwarnings("ignore")

#from io import StringIO
try:
    import lefse_utils
    print("load for offline")
except:
    print("load for online")

pd.set_option('mode.chained_assignment',None)

def first_col(input_file,sample,database,level):

    df_input = pd.read_csv(input_file, sep='\t', index_col=0)
    
    df_input = df_input[sample]
    if database == "CAZy" and "Family" in level:
        df_input = df_input.reset_index()
        df_input.columns = ["#ID"] + df_input.columns.tolist()[1:]
        first_col = df_input[["#ID"]]
        new_col = first_col.replace({'#ID' : '[0-9_]'}, {'#ID' : ''}, regex=True)
        df_input["new_column"] = new_col["#ID"] + ";" + first_col["#ID"]
        df_input = df_input.set_index(["new_column"])
        df_input = df_input.drop(["#ID"],axis =1)
        #df_input.index.name="#ID"
        #df_input = df_input.reset_index()
    return df_input

            
def last_col(input_file,sample,database,level):

    df_input = pd.read_csv(input_file, sep='\t', index_col=-1)
    df_input = df_input[sample]
    #df_input.index.name="#ID"
    
    return df_input

#conf = json.load(open("3.3.4_funcLEfSe_1.conf"))


## 读入数据
def load_data(conf):
    map_d = conf["map"]
    abundance = conf["abundance"]
    database = conf["database"]
    level = conf["level"]
    
    if u"mapdir" not in conf:
    #if not hasattr(conf, "mapdir"):
        conf["mapdir"] = conf["indir"]
 
    df_map = pd.read_csv(conf['mapdir'] + "/" + map_d,sep="\t")
    sample = df_map.iloc[:,1].tolist()

    ## database +"_" + level 在 last_col 中，则取descrption列为行名 
    last_cols = ["eggNOG_category","GO_L1","GO_L2","KEGG_L3","MetaCyc_pathway"]

    inputf = conf['indir'] + "/" + database +"_" + level + "_" + abundance +".tsv"
    if database +"_" + level in last_cols:
        df_input = last_col(inputf,sample,database,level)
    else:
        df_input = first_col(inputf,sample,database,level)

    df_input.index.name="#ID"
    df_input = df_input.reset_index()
    #df_input.columns = ["#ID"] + df_input.columns.tolist()[1:]
    
    ## 修改格式
    #df_input = df_input[df_input["#ID"].notna()] 
    #df_input = df_input.replace(["\\ -\\ ","\\ "],"_",regex=True)
    df_input = df_input.replace(";\\ ",";",regex=True)
    df_input = df_input.replace(["\\ ","/","#",":","�"],"_",regex=True)
    df_input = df_input.replace("_+","_",regex=True)
    #df_input = df_input.replace("--","-",regex=True)
    df_input = df_input.replace("-","__",regex=True)
    df_input = df_input.replace("__+","__",regex=True)
    df_input = df_input.replace({"#ID" : "\\'"}, {"#ID" : ''}, regex=True)
    #df_input = df_input.replace({"#ID" : "�"}, {"#ID" : ''}, regex=True)
    #print(df_input[["#ID"]].iloc[0,0])
    #run_whichR = len(df_input[["#ID"]].iloc[0,0].split(";"))
    
    ## 文件一
    lefse = df_input.replace({'#ID' : ';'}, {'#ID' : '|'}, regex=True)
    lefse = lefse.set_index(['#ID'])
    lefse = lefse.apply(lambda x : x*1000000,axis=0)

    ## 文件二 lefse_table 作图用丰度表
    lefse_table = df_input.replace({'#ID' : ';'}, {'#ID' : '.'}, regex=True)

    ## 文件三 lefse_tax
    lefse_tax = lefse_table[["#ID"]]
    #print(lefse_tax[["#ID"]].iloc[1,0])
    if len(str(df_input[["#ID"]].iloc[0,0]).split(";")) >1:

        if len(df_input['#ID'].str.split(';')[0]) == 3:
            #taxon = ["L1","L2","L3"]
            taxon = ["first","second","third"]
        else:
        #taxon = ["L1","L2"]
            taxon = ["first","second"]
        
    else:
        taxon = ["first"]

    s = 0
    for tax in taxon:
        n=s+1
        lefse_tax[tax] = "L" + str(n) + "__" + df_input['#ID'].str.split(';').str[s]

        #lefse_tax[tax] = tax + "__" + lefse_tax['#ID'].str.split('.').str[s]
        s+=1

    lefse_tax=lefse_tax.reset_index(drop=True)
    ## 按map文件过滤样本
    samples = df_map.iloc[:, 0]
    lefse_table0 = lefse_table.set_index("#ID")[samples].reset_index()
    lefse0 = lefse[samples].reset_index()
    return df_map, lefse_table0, lefse_tax, lefse0
## 按丰度削减数据量
def abundance(df_map, lefse_table0, df_tax, lefse0, params):
    calculate = params.get("calculate")
    abund_pre = params.get("abund_pre")

    df_map.columns = ["SampleID", "NewSampleName", "Treat1", "Treat2"][:len(df_map.columns)]

    # print(calculate)
    if calculate == "group":
        lefse_table_g = pd.concat([
            df_map.set_index("SampleID")["Treat1"],
            lefse_table0.set_index("#ID").T
        ], axis=1).groupby(["Treat1"]).mean().T.reset_index().rename(columns={
            "index": "#ID"
        })

        #se_average = lefse_table_g.mean(axis=1)
        se_average = pd.DataFrame(lefse_table0.mean(axis=1)).apply(lambda x : x/sum(x)*100,axis=0)[0].squeeze()
        lefse_table1 = lefse_table_g[ se_average > abund_pre ]
    else:
        #se_average = lefse_table0.mean(axis=1)
        se_average = pd.DataFrame(lefse_table0.mean(axis=1)).apply(lambda x : x/sum(x)*100,axis=0)[0].squeeze()
        lefse_table1 = lefse_table0[ se_average > abund_pre ]

    tax_0 = df_tax[ se_average > abund_pre ]
    lefse_0_5 = lefse0[ se_average > abund_pre ]

    return lefse_table1, tax_0, lefse_0_5


## 确定是否有subclass
def create_lefse_2(df_map, lefse_0_5):

    header = df_map.iloc[:, 2:].T.reset_index()
    lefse_1 = lefse_0_5.T.reset_index().T
    header.columns = lefse_1.columns

    lefse_2 = pd.concat([header, lefse_1], ignore_index=True, sort=True)
    lefse_2.columns = lefse_2.iloc[[0]].values[0]
    #lefse_2 = lefse_2.set_index("Treat1")
    return lefse_2


def create_lefse_in(lefse_2, subclass):
    main = lefse_utils.lefse_format_input.main

    params = {
        "input_data": lefse_2.astype("str").values.tolist(),
        "input_file": "input/lefse2.txt",
        "output_file": "lefse.in",
        
        "class": 1,
        "subject": subclass - 1,
        "norm_v": -1.0,
        "subclass": 2 if subclass == 4 else None,
        
        "output_table": "",
        "missing_p": "d",
        "subcl_min_card": 10,
        "biom_subclass": None,    
        "feats_dir": "r",
        "biom_class": None,
    }

    lefse_in = pickle.loads(main(params))  # ok
    
    return lefse_in


def create_lefse_results(lefse_in, params):
    analysis = lefse_utils.run_lefse.main
    wilcoxon_test=""
    if params.get("wilcoxon_test"):
        wilcoxon_test=1
    else:
        wilcoxon_test=0

    lefse_params = {
        "input_file": lefse_in, 
        "output_file": "lefse_results",
        "multiclass_strat": params.get("method"),   # -y
        "lda_abs_th": params.get("lda"),            # -l
        #"anova_alpha": params.get("pvalue_kw"),     # -a
        "anova_alpha": 0.05,
        "wilcoxon_alpha": 0.05,
        #"wilcoxon_alpha": params.get("pvalue_wl"),  # -w
        "only_same_subcl": params.get("wilcoxon"),  # -e
        # "min_c": params.get("wilcoxon_min"),        # --minc
        "min_c": 3,        # --minc
        #"wilc": params.get("wilcoxon_test"),        # wilc
        "wilc": wilcoxon_test,
        "curv": 0, 
        "svm_norm": 1, 
        "verbose": 0, 
        "nlogs": 3, 
        "rank_tec": "lda", 
        "strict": 0, 
        # "wilcoxon_alpha": 0.05, 
        "out_text_file": "", 
        "n_boots": 30, 
        "title": "aaa", 
        "f_boots": 0.67
    }

    # -y $method -l $lda -a $pvalue_kw -w $pvalue_wl  -e $wilcoxon --min_c $wilcoxon_min
    buffer = analysis(lefse_params)
    buffer.seek(0)
    lefse_results_xls = pd.read_csv(buffer, header=None, index_col=0, names=["Taxa", "Abundace", "Group", "LDA_score", "Pvalue"], sep="\t").fillna("")
    lefse_results = lefse_results_xls[ ~lefse_results_xls.index.isin(["unassigned", "Unassigned"]) ]
    # lefse_results = lefse_results_xls[ ~lefse_results_xls.index.isin(["Bacteria", "Archaea", "unassigned", "Unassigned"]) ]
    # lefse_results = lefse_results[ ~lefse_results.index.str.startswith('Eukaryota_') ]
    #print("lefse_results:create_lefse_results",type(lefse_results))
    return lefse_results_xls, lefse_results

def create_lefse_results_1_5(lefse_results):
    import re

    taxa = lefse_results.index.tolist()
    prefix = ["L1__", "L2__", "L3__"]
    taxa = map(lambda t: zip(prefix, str(t).split(".")), taxa)
    taxa = map(lambda t: map(lambda f: "".join(f), t), taxa)
    taxa = map(lambda t: map(lambda f: re.sub('___([a-zA-Z0-9_]*)_', lambda m: "__[" + m.group(1) + "]", f), t), taxa)
    
    lefse_results.index = map(lambda c: "|".join(c), taxa)
    lefse_results["ex1"] = map(lambda c: c[-1], taxa)
    lefse_results["ex2"] = map(lambda c: "_".join(c[-2:]), taxa)
    
    return lefse_results

def create_lefse_results_2(lefse_results_1_5):

    # columns ['index', 'Abundace', 'Group', 'LDA_score', 'Pvalue', 'ex1', 'ex2']
    origin = lefse_results_1_5.reset_index().set_index("ex1", drop=False)
    #print(origin)
    renames = lefse_results_1_5.groupby("ex1").count()["ex2"]
    renames = origin[ renames == 1].index.tolist()

    origin.loc[renames, "ex2"] = renames
    lefse_results_2 = origin.loc[:, ['index', 'Abundace', 'Group', 'LDA_score', 'Pvalue', 'ex2']].set_index("index")
    #print(lefse_results_2)
    return lefse_results_2


def analysis(conf):
    if conf["database"]=="eggNOG" and conf["level"]=="OG" or conf["database"]=="SwissProt":
        print("eggNOG_OG* 或 SwissProt* 不支持此分析")
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig = plt.figure()
        plt.axis([0, 20, 0, 20])
        t="The data does not support this analysis."
        plt.text(10, 10, t, fontsize=20, style='oblique', ha='center',va='top')#,wrap=True)
        plt.xticks([])
        plt.yticks([])
        plt.axis("off")
        plt.savefig(conf["outdir"]+"/lefse_cladogram.png")
        plt.savefig(conf["outdir"]+"/lefse_cladogram.pdf")
        plt.savefig(conf["outdir"]+"/lefse_cladogram.svg")
        plt.savefig(conf["outdir"]+"/lefse_effect_size_rank.png")
        plt.savefig(conf["outdir"]+"/lefse_effect_size_rank.pdf")
        plt.savefig(conf["outdir"]+"/lefse_effect_size_rank.svg")
        empty_bin=""
        with open(conf["outdir"]+"/lefse_cladogram.bin","w") as lefse_bin:
            lefse_bin.write(empty_bin)
        empty_xls="Taxa\tAbundace\tGroup\tLDA_score\tPvalue"
        with open(conf["outdir"]+"/lefse_results.xls","w") as lefse_xls:
            lefse_xls.write(empty_xls)
    else: 
        df_map, lefse_table0, df_tax, lefse0 = load_data(conf)
        subclass = len(df_map.columns)
        lefse_table, lefse_tax, lefse_0_5 = abundance(df_map, lefse_table0, df_tax, lefse0, conf)
        lefse_2 = create_lefse_2(df_map, lefse_0_5)
        lefse_in = create_lefse_in(lefse_2, subclass)
        lefse_results_xls, lefse_results = create_lefse_results(lefse_in, conf)
        lefse_results_1_5 = create_lefse_results_1_5(lefse_results)
        lefse_results_2 = create_lefse_results_2(lefse_results_1_5)
    
        lefse_table.to_csv(conf["outdir"]+"/lefse_table_2.txt",sep="\t", index=None)
        lefse_tax = lefse_tax.dropna(axis=0, how='all')
        lefse_tax.to_csv(conf["outdir"]+"/lefse_tax_2.txt",sep="\t", index=None)
    
        lefse_results_xls.to_csv(conf["outdir"]+"/lefse_results.xls",sep="\t")
        lefse_results_2.to_csv(conf["outdir"]+"/lefse_results_2.txt",sep="\t",header=0)
        print("python end")
        R_path = os.path.split(os.path.realpath(__file__))[0]
        if conf['mapdir'] == "input":
            os.system('Rscript ' + R_path + '/3.3.4_funcLEfSe_1.R ' + R_path + '/3.3.4_funcLEfSe_2.conf')
            print("R1 end")
            os.system('Rscript ' + R_path + '/3.3.4_funcLEfSe_2.R ' + R_path + '/3.3.4_funcLEfSe_3.conf')
        else:
            os.system('Rscript ' + R_path + '/3.3.4_funcLEfSe_1.R ' + R_path + '/3.3.4_funcLEfSe_2_default.conf')
            print("R1 end")
            os.system('Rscript ' + R_path + '/3.3.4_funcLEfSe_2.R ' + R_path + '/3.3.4_funcLEfSe_3_default.conf')
    
        #return run_which
    
    
if __name__ == "__main__":
    ## 加载配置
    conf = json.load(open(argv[1]))
    #run_whichR = analysis(conf)
    analysis(conf)

