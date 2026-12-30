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
#from io import StringIO
try:
    import lefse_utils
    print("load for offline")
except:
    print("load for online")

pd.set_option('mode.chained_assignment',None)
## 读入数据
def load_data(conf):
    if u"mapdir" not in conf:
        conf["mapdir"] = conf["indir"]
    map_d = conf["map"]
    abundance= conf["abundance"]
    df_map = pd.read_csv(conf["mapdir"] + "/" + map_d,sep="\t")
    ## 分组数需要大于等于2
    import sys
    if len(df_map[df_map.columns[2]].value_counts()) < 2:
        print("分组数需大于等于2")
        sys.exit(0)
    ## 每组样本数需大于等于3
    if min(df_map[df_map.columns[2]].value_counts().to_list()) < 3:
        print("每组样本数需大于等于3")
        sys.exit(0)

    df_input = pd.read_csv(conf['indir'] + "/taxa_table_species_" + conf['abundance'] + ".tsv",sep='\t', index_col=-1)
    #df_input = pd.read_csv(conf['indir'] + "/" + conf['input'], sep='\t', index_col=-1)
    df_input = df_input.drop('species',axis=1)
    #df_input = df_input.drop([df_input.columns.tolist()[0:][0]],axis=1)
    
    ## 计算相对丰度
    #df_input = df_input.apply(lambda x : x/sum(x),axis=0)
    df_input = df_input.reset_index()
    
    ### 格式修改
    df_input = df_input.rename(columns={"taxonomy":"#ID"})
    filter_pattern = "^[Uu]nclassified" 
    df_input = df_input[ df_input["#ID"].apply(lambda x: False if re.search(filter_pattern, x) else True) ]
    #df_input = df_input.replace({'#ID' : ';\\ '}, {'#ID' : ';'}, regex=True)
    ## df_input = df_input.replace({'#ID' : ';[pcofgs]_'}, {'#ID' : ';'}, regex=True)
    ## df_input = df_input.replace({'#ID' : '^[dk]_'}, {'#ID' : ''}, regex=True)
    ###############
    df_input = df_input.replace({'#ID' : '^[k]_'}, {'#ID' : 'd__'}, regex=True)
    df_input = df_input.replace({'#ID' : '^[d]_'}, {'#ID' : 'd__'}, regex=True)
    df_input = df_input.replace({'#ID' : ';p_'}, {'#ID' : ';p__'}, regex=True)
    df_input = df_input.replace({'#ID' : ';c_'}, {'#ID' : ';c__'}, regex=True)
    df_input = df_input.replace({'#ID' : ';o_'}, {'#ID' : ';o__'}, regex=True)
    df_input = df_input.replace({'#ID' : ';f_'}, {'#ID' : ';f__'}, regex=True)
    df_input = df_input.replace({'#ID' : ';g_'}, {'#ID' : ';g__'}, regex=True)
    df_input = df_input.replace({'#ID' : ';s_'}, {'#ID' : ';s__'}, regex=True)    
    ###############
    df_input = df_input.replace({'#ID' : '[-\\ ]'}, {'#ID' : '_'}, regex=True)
    df_input = df_input.replace({'#ID' : r'[Uu]nclassified_[dpcofgs]_'}, {'#ID' : 'unclassified_'}, regex=True)
    #df_input = df_input.replace({'#ID' : r'[Uu]nclassified.*'}, {'#ID' : ''}, regex=True)
    df_input = df_input.replace({'#ID' : ';+'}, {'#ID' : ';'}, regex=True)
    df_input = df_input.replace({'#ID' : ';$'}, {'#ID' : ''}, regex=True)
    df_input = df_input.replace({"#ID" : "\\'"}, {"#ID" : ''}, regex=True)
    ## 文件一 lefse
    #lefse = df_input.replace({'#ID' : ';unclassified_.*'}, {'#ID' : ''}, regex=True)
    # lefse = df_input.replace({'#ID' : ';unclassified_[a-zA-Z0-9]*'}, {'#ID' : ';'}, regex=True)
    # lefse = df_input.replace({'#ID' : ';+$'}, {'#ID' : ''}, regex=True)
    # lefse = lefse.set_index("#ID")
    # lefse = lefse.apply(lambda x : x*1000000,axis=0)
    # lefse = lefse.reset_index()
    # lefse = lefse.replace({'#ID' : ';$'}, {'#ID' : ''}, regex=True)
    # lefse = lefse.replace({'#ID' : ';'}, {'#ID' : '|'}, regex=True)
    # lefse = lefse.replace({'#ID' : '|$'}, {'#ID' : ''}, regex=True)

    #lefse.to_csv("lefse.txt",sep="\t", index=None)

    # ## 文件二 lefse_table 作图用丰度表
    # lefse_table = df_input.replace({'#ID' : ';'}, {'#ID' : '.'}, regex=True)
    
    ## 文件三 lefse_tax
    #lefse_tax = lefse_table[["#ID"]]
    lefse_tax = df_input[["#ID"]]
    lefse_tax = lefse_tax.replace(';','.',regex=True) #[["#ID"]]
    taxon = ["domain","phylum","class","order","family","genus","species"]
    s = 0
    for tax in taxon:
        #lefse_tax[tax] = tax[0]+ "__" + lefse_tax['#ID'].str.split('.').str[s]
        lefse_tax[tax] = lefse_tax['#ID'].str.split('.').str[s]
        s+=1
    lefse_tax = lefse_tax.replace({'#ID' : '.[pcofgs]__'}, {'#ID' : '.'}, regex=True)
    lefse_tax = lefse_tax.replace({'#ID' : '^[d]__'}, {'#ID' : ''}, regex=True)
    lefse_tax = lefse_tax.reset_index().drop('index',axis=1)

    df_input = df_input.replace({'#ID' : ';[pcofgs]__'}, {'#ID' : ';'}, regex=True)
    df_input = df_input.replace({'#ID' : '^[d]__'}, {'#ID' : ''}, regex=True)
    lefse = df_input.replace({'#ID' : ';unclassified_[a-zA-Z0-9]*'}, {'#ID' : ';'}, regex=True)
    lefse = df_input.replace({'#ID' : ';+$'}, {'#ID' : ''}, regex=True)
    lefse = lefse.set_index("#ID")
    lefse = lefse.apply(lambda x : x*1000000,axis=0)
    lefse = lefse.reset_index()
    lefse = lefse.replace({'#ID' : ';$'}, {'#ID' : ''}, regex=True)
    lefse = lefse.replace({'#ID' : ';'}, {'#ID' : '|'}, regex=True)
    lefse = lefse.replace({'#ID' : '|$'}, {'#ID' : ''}, regex=True)



     ## 文件二 lefse_table 作图用丰度表
    lefse_table = df_input.replace({'#ID' : ';'}, {'#ID' : '.'}, regex=True)

    ## 按map文件过滤样本
    samples = df_map.iloc[:, 0]
    lefse_table0 = lefse_table.set_index("#ID")[samples].reset_index()

  
    lefse0 = lefse.set_index("#ID")[samples].reset_index()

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
        lefse_table1 = lefse_table_g[ se_average > float(abund_pre) ]
    else:
        #se_average = lefse_table0.mean(axis=1)
        se_average = pd.DataFrame(lefse_table0.mean(axis=1)).apply(lambda x : x/sum(x)*100,axis=0)[0].squeeze()

        lefse_table1 = lefse_table0[ se_average > float(abund_pre) ]


    tax_0 = df_tax[ se_average > float(abund_pre) ]
    lefse_0_5 = lefse0[ se_average > float(abund_pre) ]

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
    #from Async_Task.analysis.lefse_utils.lefse_format_input import main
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
        # "anova_alpha": params.get("pvalue_kw"),     # -a
        "anova_alpha": 0.05,
        "wilcoxon_alpha": 0.05,
        # "wilcoxon_alpha": params.get("pvalue_wl"),  # -w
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
    #print(lefse_results)
    return lefse_results_xls, lefse_results

def create_lefse_results_1_5(lefse_results):
    import re
    
    taxa = lefse_results.index.tolist()
    prefix = ["k__", "p__", "c__", "o__", "f__", "g__", "s__"]
    taxa = map(lambda t: zip(prefix, t.split(".")), taxa)
    taxa = map(lambda t: map(lambda f: "".join(f), t), taxa)
    taxa = map(lambda t: map(lambda f: re.sub('___([a-zA-Z0-9_]*)_', lambda m: "__[" + m.group(1) + "]", f), t), taxa)
    
    lefse_results.index = map(lambda c: "|".join(c), taxa)
    lefse_results["ex1"] = map(lambda c: c[-1], taxa)
    lefse_results["ex2"] = map(lambda c: "_".join(c[-2:]), taxa)
    return lefse_results

def create_lefse_results_2(lefse_results_1_5):

    # columns ['index', 'Abundace', 'Group', 'LDA_score', 'Pvalue', 'ex1', 'ex2']
    origin = lefse_results_1_5.reset_index().set_index("ex1", drop=False)
    renames = lefse_results_1_5.groupby("ex1").count()["ex2"]
    renames = origin[ renames == 1].index.tolist()

    origin.loc[renames, "ex2"] = renames
    lefse_results_2 = origin.loc[:, ['index', 'Abundace', 'Group', 'LDA_score', 'Pvalue', 'ex2']].set_index("index")
    return lefse_results_2


def analysis(conf):
    df_map, lefse_table0, df_tax, lefse0 =load_data(conf)
    subclass = len(df_map.columns)
    lefse_table, lefse_tax, lefse_0_5 = abundance(df_map, lefse_table0, df_tax, lefse0, conf)
    lefse_2 = create_lefse_2(df_map, lefse_0_5)
    lefse_in = create_lefse_in(lefse_2, subclass)
    lefse_results_xls, lefse_results = create_lefse_results(lefse_in, conf)
    lefse_results_1_5 = create_lefse_results_1_5(lefse_results)
    lefse_results_2 = create_lefse_results_2(lefse_results_1_5)

    lefse_table.to_csv(conf["outdir"]+"/lefse_table_2.txt",sep="\t", index=None)
    lefse_tax.to_csv(conf["outdir"]+"/lefse_tax_2.txt",sep="\t", index=None)
    lefse_results_xls.to_csv(conf["outdir"]+"/lefse_results.xls",sep="\t")
    lefse_results_2.to_csv(conf["outdir"]+"/lefse_results_2.txt",sep="\t",header=0)
if __name__ == "__main__":
    ## 加载配置
    conf = json.load(open(argv[1]))
    analysis(conf)
    R_path = os.path.split(os.path.realpath(__file__))[0]
    print("R_path",R_path)
    if conf['mapdir'] == "input":
        print('Rscript ' + R_path + '/2.4.4_taxLEfSe_2.R ' + R_path + '/2.4.4_taxLEfSe_3.conf')
        os.system('Rscript ' + R_path + '/2.4.4_taxLEfSe_1.R ' + R_path + '/2.4.4_taxLEfSe_2.conf')
        os.system('Rscript ' + R_path + '/2.4.4_taxLEfSe_2.R ' + R_path + '/2.4.4_taxLEfSe_3.conf')
    else:
    	if conf['indir'].split("/")[-1] == "1.5.2_TaxonAbdByGenes":
            print('Rscript ' + R_path + '/2.4.4_taxLEfSe_2.R ' + R_path + '/2.4.4_taxLEfSe_3_default_genes.conf')
            os.system('Rscript ' + R_path + '/2.4.4_taxLEfSe_1.R ' + R_path + '/2.4.4_taxLEfSe_2_default_genes.conf')
            os.system('Rscript ' + R_path + '/2.4.4_taxLEfSe_2.R ' + R_path + '/2.4.4_taxLEfSe_3_default_genes.conf')
    	else: 
            os.system('Rscript ' + R_path + '/2.4.4_taxLEfSe_1.R ' + R_path + '/2.4.4_taxLEfSe_2_default_reads.conf')
            os.system('Rscript ' + R_path + '/2.4.4_taxLEfSe_2.R ' + R_path + '/2.4.4_taxLEfSe_3_default_reads.conf')
