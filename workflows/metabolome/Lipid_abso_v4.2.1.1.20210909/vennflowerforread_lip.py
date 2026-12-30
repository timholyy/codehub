#!/usr/bin/env python
# -*- coding: utf-8 -*-
##__author__: zhenyu.lu
## _time_:20200929

import os
import argparse
import subprocess
import sys
import time
import glob
from collections import defaultdict
import pandas as pd
import numpy as np

def GetArgs():
    parser = argparse.ArgumentParser(description="pipeline for unTargetMet.analysis")
    parser.add_argument('--result',required=True,
                        help='附件1_样本POS_定性.xlsx')
    parser.add_argument('--outfile',required=True,
                        help='the information of sample and group names')
    args = parser.parse_args()
    return args

class dir_tools(object):
    def __init__(self):
        self.name = "dir_tools"
        self.list = "full_path;binpath"
    def full_path(self,dir):
        dirs = os.path.abspath(dir)
        if not os.path.exists(dirs):
            os.mkdir(dirs)
        return dirs
    def full_path_file(self,file):
        dirs = os.path.abspath(file)
        if not os.path.exists(dirs):
            print ("there is not %s ,please check it !" % dirs)
        return dirs
    def binpath(self):
        binpath = sys.path[0]+"/bin/"
        return binpath

def filterDataFrame(df):
    df1  = df[(df['VIP'] > 1) & (df['P-value'] < 0.05)]
    df2 = df[(df['VIP'] > 1) & (df['P-value'] >= 0.05) & (df['P-value'] < 0.1)]
    dfall = df1.append(df2)
    return dfall,df1,df2

def filterOnewayFrame(df):
    df1 = df[df['P-value'] < 0.05]
    df2 = df[(df['P-value'] >= 0.05) & (df['P-value'] < 0.1)]
    dfall = df1.append(df2)
    return dfall, df1, df2





def get_10_list(all_gene,genes):
    listout = []
    for each in all_gene:
        if each in genes:
            listout.append(1)
        else:
            listout.append(0)
    return listout
def main():
    args = GetArgs()
    resultfile = os.path.abspath(args.result)
    outfile = os.path.abspath(args.outfile)
    #excelfile = pd.ExcelFile(resultfile)
    #sheetnamelist = excelfile.sheet_name
    #print(sheetnamelist)
    result_dict = {}
    df = pd.read_excel(resultfile,sheet_name=None)
    max_len = 0
    for eachkey,eachdf in df.items():
        if "_vs_" in eachkey:
            eachdfall,eachdf1,eachdf2 = filterDataFrame(eachdf)
        else:
            eachkey = eachkey.replace(r"|","_")
            eachdfall,eachdf1,eachdf2 = filterOnewayFrame(eachdf)
        outlist = list(set(eachdf1["LipidIon"]))
        if len(outlist) > 0:
            result_dict[eachkey] = outlist
        else:
            continue
        outlen = len(outlist)
        if outlen > max_len:
            max_len = outlen
    result_df = pd.DataFrame()
    if len(result_dict) < 6:
        for eachname,eachlist in result_dict.items():
            eachlist = eachlist + [eachlist[0]]*(max_len-len(eachlist))
            result_df[eachname] = eachlist
        result_df.to_csv(outfile,sep="\t",header=1,index=0)
    else:
        all_gene_set = []
        for i in result_dict.values():
            all_gene_set += i
        all_gene = list(set(all_gene_set))
        result_df["LipidIon"] = all_gene
        for name,genes in result_dict.items():
            list10 = get_10_list(all_gene,genes)
            result_df[name] = list10
        result_df.to_csv(outfile, sep="\t", header=1, index=0)

if __name__ == '__main__':
    main()

