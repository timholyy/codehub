import argparse
import sys
import os
import numpy as np
import glob
import re
import pandas as pd
import json
from collections import defaultdict

diffRegulateColumn=8
noDiffTag="Nodiff"
upTag="Up Regulation"
downTag="Down Regulation"

scriptDir=os.path.dirname(os.path.realpath(__file__))

def make_dir(dir):
    if not os.path.exists(dir):
        dir=os.path.expanduser(os.path.realpath(dir))
        os.makedirs(dir)

def pandaDf2dict(matrix):

    result=dict()
    result["categories"]=matrix.index.tolist()
    result["value"]=list()
    result["value"].append({"name":"down","data":matrix.Down.tolist()})
    result["value"].append({"name":"up","data":matrix.Up.tolist()})
    return result

def loadTF(tf):
    readfile=open(tf,"r")
    gene2tf=dict()
    for line in readfile:
        if line.startswith("Gene_ID"): 
            continue
        line_array=line.strip().split("\t")
        gene2tf[line_array[0]]=line_array
    readfile.close()
    return gene2tf



def main(conf):
    dIn=conf[0]
    dOut=conf[1]
    allTF=conf[2]
    log2FC=conf[3]
    pvalue=conf[4]
    diffFiles= glob.glob(dIn+"/read_count.*.DESeq.DE_results")
    # try:
    #     diffFiles.remove(dIn+"/TF.detail.xls")
    # except:
    #     pass

    gene2tf=loadTF(tf=allTF)

    stat_dict=dict()
    for diff in diffFiles:
        # match=re.search(r'([^\/]+_vs_[^\/]+)\.\w+\.xls',diff)
        match=re.search(r'read_count.(.*?).DESeq.DE_results',diff)
        diffgroup=match.group(1)
        stat_dict[diffgroup]=dict()
        DFL=open(diff,"r")
        file_head=DFL.readline().strip().split("\t")
        #regulation_col=file_head.index("Regulation")
        wfile=open(dOut+"/"+diffgroup+".TF.deg.xls","w")
        wfile.write("Gene_ID\tSymbol\tFamily\tDescription\tRegulation\n")
        up_stat={}
        down_stat={}
        diff_stat={}
        for line in DFL:
            line_array=line.strip().split("\t")
            if line_array[0] not in  gene2tf:
                continue
            #print(gene2tf[line_array[0]][2])
            up_stat.setdefault(gene2tf[line_array[0]][2],0)
            down_stat.setdefault(gene2tf[line_array[0]][2],0)
            diff_stat.setdefault(gene2tf[line_array[0]][2],0)
            #regulation_type=line_array[regulation_col]
            #统计tf家族的
            if (float(line_array[5])<log2FC and float(line_array[5])>-log2FC) or float(line_array[6]) > pvalue:
                regulation_type=noDiffTag
                continue
            if float(line_array[5]) >= log2FC and   float(line_array[6]) <= pvalue:
                up_stat[gene2tf[line_array[0]][2]]+=1
                regulation_type=upTag
            if float(line_array[5]) <= -log2FC and   float(line_array[6]) <= pvalue: 
                down_stat[gene2tf[line_array[0]][2]]+=1
                regulation_type=downTag
            diff_stat[gene2tf[line_array[0]][2]]+=1
            newtf=gene2tf[line_array[0]][:]
            newtf.append(regulation_type)
            wfile.write("\t".join(newtf)+"\n")
        DFL.close()
        wfile.close()
        stat_dict[diffgroup]["Up"]=up_stat
        stat_dict[diffgroup]["Down"]=down_stat
        stat_dict[diffgroup]["diff"]=diff_stat
        

    result_dict=dict()
    for group in stat_dict.keys():
        diff_stat=stat_dict[group]
        #为了按照diff降序排列，先将字典转成df，
        stat_array=[]
        df_index=[]
        for sub in diff_stat["diff"].keys():
            if diff_stat["diff"][sub] < 1:
                continue
            stat_array.append([stat_dict[group]["Up"].get(sub, 0),stat_dict[group]["Down"].get(sub, 0),stat_dict[group]["diff"].get(sub,0)])
            df_index.append(sub)
        try:
            data=np.array(stat_array)
            df=pd.DataFrame(data,columns=["Up","Down","Total"],index=df_index)
            sort_df=df.sort_values("Total",ascending=False)
            sort_df.to_csv(dOut+"/"+group+".TF.deg.stat.xls",sep="\t",index_label="family")
            result_dict[group]=pandaDf2dict(sort_df)
        except ValueError:
            result_dict[group]={"messages":"No different expressed gene found in TFs "}
            with open(dOut+"/"+group+".TF.deg.stat.xls","w") as out:
                out.write("Family\tUp\tDown\tTotal")
    for group in stat_dict.keys():
        os.system(f'Rscript {scriptDir}/TF.deg.stat.R {dOut}/{group}.TF.deg.stat.xls {dOut} {group}')

    # if "celery" in argv[0]:
    #     # 把结果集合直接返回给celery
    #     return result_dict
    # else:    
    #     # write json
    #     with open(argv[2], "w") as result_json:
    #         result_json.write(json.dumps( result_dict, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='auto cloud analysis .')
    parser.add_argument('-d', "--DESEQ_dir",action='store',dest='DESEQ_dir',
                        help='DESeq Result Dir')
    parser.add_argument('-t', "--all_TF",action='store',dest='all_TF',
                        help='TF.detail.xls ')
    parser.add_argument('-p', "--pvalue",action='store',type=float,dest='pvalue',default = 0.05,
                        help='pvalue value')
    parser.add_argument('-l', "--log2FC",action='store',type=float,dest='log2FC',default = 1,
                        help='log2FC ')
    parser.add_argument('-o', "--outdir",action='store',dest='outdir',default = './',
                        help='output dir')
    args = parser.parse_args()
    if not args.DESEQ_dir or not args.all_TF or not args.all_TF:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)

    outdir=os.path.realpath(args.outdir)
    make_dir(outdir)
    # load conf
    conf = [args.DESEQ_dir,outdir,args.all_TF,args.log2FC,args.pvalue]
    main(conf)
    
