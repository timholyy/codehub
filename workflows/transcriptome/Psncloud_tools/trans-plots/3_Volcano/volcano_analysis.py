#!/usr/bin/python
# -*- coding: UTF-8 -*- 

from sys import argv
from os.path import basename
import math
import re
import json
import numpy as np

def main(inputfile,FC,sigLevel,ylimit,outdir):
    log2fc=float(math.log(float(FC),2))
    sigLevel=float(sigLevel)
    volcano={}
    volcano["plot_data"]={}
    lfcs=[]
    pqs=[]

    FL = open(inputfile,'r')
    next(FL)
    for line in FL:
        if line.split():
            pass
        else:
            continue
#        if line.strip().startswith('id\t'):
#            continue
        lines = line.strip().split('\t')
        if 'NA' in lines:
            continue

        gene=lines[0]
        volcano["plot_data"][gene]={}
        lfc, p=lines[1], lines[2]
        
        #火山图横坐标
        volcano["plot_data"][gene]["x"]=lfc             
        if lfc != '-Inf' and lfc != 'Inf':
            lfcs.append(float(lfc))
        #判断上下调
        if float(lfc)>log2fc and float(p)<sigLevel:
            Regulation='Up'
        elif float(lfc)<-1*log2fc and float(p)<sigLevel:
            Regulation='Down'
        else:
            Regulation='Nodiff'
        #确定火山图纵坐标
        if p=='0':
            logp='Inf'
        else:
            logp=-1*math.log10(float(p))
            pqs.append(logp)
        volcano["plot_data"][gene]["y"]=logp
        #上下调
        volcano["plot_data"][gene]["Regu"]=Regulation

    #format(1.23456, '.6f')
    max_lfc=max(lfcs)
    min_lfc=min(lfcs)
    max_p=max(pqs)

    ##
    for gene in volcano["plot_data"].keys():
        if volcano["plot_data"][gene]["x"]=='-Inf':
            volcano["plot_data"][gene]["x"]=min_lfc
        elif volcano["plot_data"][gene]["x"]=='Inf':
            volcano["plot_data"][gene]["x"]=max_lfc
        volcano["plot_data"][gene]["x"]=float(format(float(volcano["plot_data"][gene]["x"]),'.6f'))

        if volcano["plot_data"][gene]["y"]=='Inf':
            volcano["plot_data"][gene]["y"]=max_p
        volcano["plot_data"][gene]["y"]=float(format(float(volcano["plot_data"][gene]["y"]),'.6f'))

    ##
    if ylimit != 'None':
        ylimit=float(ylimit)
        for gene in list(volcano["plot_data"].keys()):
            if volcano["plot_data"][gene]["y"] > ylimit:
                del volcano["plot_data"][gene]

    diffGenes=[]
    for gene in volcano["plot_data"].keys():
        if volcano["plot_data"][gene]["Regu"]!="Nodiff":
            diffGenes.append(gene)

    volcano_bak=volcano.copy()

########去重
    foo = np.array(list(volcano.get("plot_data").items()))
    plot_data = np.array([
        [
            v.get("x"),
            v.get("y"),
            k
        ]
        for k, v in foo
    ])

    foo = plot_data[:, :2].astype("float").round(1)
    foo = foo[:, 0] + foo[:, 1] * 1j
    idx = np.unique(foo, return_index=True)[1]
    plot_data = plot_data[idx]
    volcano["plot_data"] = {
        k: volcano.get("plot_data").get(k)
        for _, _, k in plot_data
    }
        
    for gen in diffGenes:
        if gen not in volcano["plot_data"].keys():
            volcano["plot_data"][gen]=volcano_bak["plot_data"][gen]

    volcano["hline"]=float(format(-1*math.log10(float(sigLevel)),'.6f'))
    volcano["vline"]=log2fc
    volcano["x_min"]=float(format(min_lfc, '.6f'))
    volcano["x_max"]=float(format(max_lfc, '.6f'))
    volcano["y_min"]=float(0)
    if ylimit=='None':
        volcano["y_max"]=float(format(max_p, '.6f'))    
    else:
        volcano["y_max"]=float(ylimit)

    out_file = outdir + '/' + "data.json"
    with open(out_file, "w") as f:
        f.write(json.dumps(volcano, indent=4))


if  __name__ == '__main__':
    # load config
    conf = json.load(open(argv[1]))
    inputfile=conf["input"]
    FC=conf["FC"]
    sigLevel=conf["sigLevel"]
    ylimit=conf["ylimit"]
    outdir=conf["outdir"]
    main(inputfile,FC,sigLevel,ylimit,outdir)  
