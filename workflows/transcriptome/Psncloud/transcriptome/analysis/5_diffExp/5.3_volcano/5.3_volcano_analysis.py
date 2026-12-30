#!/usr/bin/python
# -*- coding: UTF-8 -*- 

from sys import argv
from os.path import basename
import math
import re
import json
import numpy as np

def main(inputfiles,FC,sigMethod,sigLevel,outdir):
    files=[]
    files=inputfiles.strip().split(",")

    for file in files:
        matchObj = re.match(r'(\S+_vs_\S+)\.(\w+)\.xls', basename(file))
        compare=matchObj.group(1)
        method=matchObj.group(2)
        
        V_MA={}
        V_MA["hline"]=float(format(-1*math.log10(float(sigLevel)),'.6f'))
        V_MA["vline"]=float(math.log(float(FC),2))
        V_MA["y_min"]=float(0)
        V_MA["plot_data"]={}

        lfcs=[]
        pqs=[]
        logcounts=[]

        FL = open(file,'r')
        for line in FL:
            if line.strip().startswith('id\t'):
                pass
            else:
                lines = line.strip().split('\t')
                gene=lines[0]
                V_MA["plot_data"][gene]={}
                if method=='DESeq':
                    lfc, p, q, Regulation = lines[5], lines[6], lines[7], lines[8]
                    lines[2]=float(lines[2])
                    lines[3]=float(lines[3])
                    logcount=0.5*(math.log((lines[2]+1)*(lines[3]+1),2))
                elif method=='edgeR':
                    lfc, p, q, Regulation = lines[1], lines[3], lines[4], lines[5]
                    logcount = float(lines[2])
                elif method=='DESeq2':
                    lfc, p, q, Regulation = lines[2], lines[5],lines[6], lines[7]
                    lines[1]=float(lines[1])
                    logcount=math.log(lines[1]+1,2)
                
                Regulation=Regulation.replace(' Regulation','')
                #火山图横坐标               
                if lfc != '-Inf' and lfc != 'Inf':
                    lfcs.append(float(lfc))

                V_MA["plot_data"][gene]["x"]=lfc

                #确定火山图纵坐标
                if sigMethod=='pvalue':
                    if p=='0':
                        p='Inf'
                    else:
                        p=float(p)
                        p=-1*math.log10(p)
                        pqs.append(p)
                    V_MA["plot_data"][gene]["y"]=p
                elif sigMethod=='padjust':
                    if q=='0':
                        q='Inf'
                    else:
                        q=float(q)
                        q=-1*math.log10(q)
                        pqs.append(q)    
                    V_MA["plot_data"][gene]["y"]=q

                #MA图横坐标
                logcount=float(logcount)
                logcounts.append(logcount)
                V_MA["plot_data"][gene]["A"]=logcount
                #上下调
                V_MA["plot_data"][gene]["Regu"]=Regulation
			
        #format(1.23456, '.6f')
        max_lfc=max(lfcs)
        min_lfc=min(lfcs)
        newpq=max(pqs)
        max_A=max(logcounts)
        min_A=min(logcounts)

        V_MA["x_max"]=float(format(max_lfc, '.6f'))
        V_MA["x_min"]=float(format(min_lfc, '.6f'))
        V_MA["y_max"]=float(format(newpq, '.6f'))
        V_MA["A_max"]=float(format(max_A, '.6f'))
        V_MA["A_min"]=float(format(min_A, '.6f'))

        ##
        for gene in V_MA["plot_data"].keys():
            if V_MA["plot_data"][gene]["x"]=='-Inf':
                V_MA["plot_data"][gene]["x"]=min_lfc
            elif V_MA["plot_data"][gene]["x"]=='Inf':
                V_MA["plot_data"][gene]["x"]=max_lfc
            V_MA["plot_data"][gene]["x"]=float(format(float(V_MA["plot_data"][gene]["x"]),'.6f'))

            if V_MA["plot_data"][gene]["y"]=='Inf':
                V_MA["plot_data"][gene]["y"]=newpq
            V_MA["plot_data"][gene]["y"]=float(format(float(V_MA["plot_data"][gene]["y"]),'.6f'))

            V_MA["plot_data"][gene]["A"]=float(format(float(V_MA["plot_data"][gene]["A"]),'.6f'))


     
        #data_json=outdir + '/' + compare + ".json"
        #with open(data_json, "w") as result_json:
        #    result_json.write(json.dumps(V_MA,indent=2))
        
        diffGenes=[]
        for gene in V_MA["plot_data"].keys():
            if V_MA["plot_data"][gene]["Regu"]!="Nodiff":
                diffGenes.append(gene)

        V_MA_bak=V_MA.copy()        

        foo = np.array(list(V_MA.get("plot_data").items()))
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
        V_MA["plot_data"] = {
            k: V_MA.get("plot_data").get(k)
            for _, _, k in plot_data
        }
        
        for gen in diffGenes:
            if gen not in V_MA["plot_data"].keys():
                V_MA["plot_data"][gen]=V_MA_bak["plot_data"][gen]

        out_file = outdir + '/' + compare + ".json"
        with open(out_file, "w") as f:
            f.write(json.dumps(V_MA, indent=4))

if  __name__ == '__main__':
    # load config
    conf = json.load(open(argv[1]))
    inputfiles=conf["input"]
    FC=conf["FC"]
    sigMethod=conf["sigMethod"]
    sigLevel=conf["sigLevel"]
    outdir=conf["outdir"]
    main(inputfiles,FC,sigMethod,sigLevel,outdir)  
