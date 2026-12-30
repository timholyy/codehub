import pandas as pd
import sys
import os
import argparse
import glob
import openpyxl

parser = argparse.ArgumentParser()
parser.add_argument('-o', '--outdir', help = 'outdir, default .', dest = 'outdir')
parser.add_argument('-i', '--input',help = 'input file or dir', dest = 'input', nargs = '+', required = "T")
parser.add_argument('-s', '--sheet',help = 'input sheet name', dest = 'sheetName',default = 'Sheet1')
parser.add_argument('-c', '--check',help = 'check sheet name', dest = 'check', action='store_true', default=False)
args = parser.parse_args()


def transform(file):
    wb = openpyxl.load_workbook(file)
    allsheets = wb.sheetnames
    if(args.check):
        print(file+": "+",".join(allsheets))
    else:
        dir_name = os.path.dirname(file)
        base_name = os.path.basename(file)
        if(not args.outdir):
            if(not dir_name):
                dir_name = "./"
                out = dir_name
        else:
            out = args.outdir
        fileparse=os.path.splitext(base_name)
        if(fileparse[1] != ".xlsx"):
            print(file+": not excel...")
        else:
            df = pd.read_excel(file, sheet_name=args.sheetName, header=None)
            print(file+': start write...')
            df.to_csv(out+"/"+fileparse[0]+".txt", header=None, sep='\t', index=False)
            print(file+': done write...')
        


if(args.outdir):
    if not os.path.exists(args.outdir):
        os.mkdir(args.outdir)

for id in args.input:
    if os.path.isfile(id):
        transform(id)
    else:
        for file in os.walk(id)[2]:
            if os.path.splitext(file)[1]=='.xlsx':
                transform(file)
