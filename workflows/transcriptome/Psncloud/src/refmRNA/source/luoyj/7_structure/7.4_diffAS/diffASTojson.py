# -*- coding: utf-8 -*-

from sys import argv
import os,re
import json
import pandas as pd
import argparse
from argparse import RawTextHelpFormatter

def main():
    parser = argparse.ArgumentParser(description=help,formatter_class=RawTextHelpFormatter)
    parser.add_argument('-i', '--indir', help='the diffAS cloud dir', required=True)
    parser.add_argument('-o', '--outdir', help='the output dir,required', required=True)
    argv = parser.parse_args()

    indir = argv.indir
    sumFileList = os.listdir(indir)

    summary = {}
    pattern = r'(\S+_vs_\S+)\.summary.txt'
    for sumFile in sumFileList:
        if re.match(pattern,sumFile):
            contrast = re.search(pattern,sumFile).group(1)
            if contrast not in summary:
                summary[contrast] = []
            file = pd.read_csv(indir+"/"+sumFile,header=0,index_col=0,sep='\t')
            for i in file.columns.tolist():
                tmp = {}
                tmp['name'] = i
                tmp['data'] = file[i].loc['A3SS':'MXE'].tolist()
                summary[contrast].append(tmp)
    result={'plot_data':summary,
    'categories' : ["A3SS", "A5SS", "SE", "RI", "MXE"]
    }

    result_json = open(os.path.join(argv.outdir,'data.json'),'w')
    result_json.write(json.dumps(result, indent=2,separators=(',', ':')))

if __name__ == '__main__':
    main()

