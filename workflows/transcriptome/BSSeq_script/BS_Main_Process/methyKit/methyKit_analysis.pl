import argparse
import sys
import os
import glob
import re
import json
from collections import defaultdict

scriptDir=os.path.dirname(os.path.realpath(__file__))

def make_dir(dir):
    if not os.path.exists(dir):
        dir=os.path.expanduser(dir)
        os.makedirs(dir)
        

def methykit_prepare(input_dir,outdir):
    global CX_report
    CX_report={}
    infile=glob.glob(f"{input_dir}/*/*CX_report.txt")
    for meth_file in infile:
        with open(meth_file,"r") as fi:
            sample=re.search(r'/([^\/]+)_clean',meth_file).group(1)
            CX_report[sample]=meth_file
            fw=open(f"{outdir}/{sample}.bismark.CG.txt","w")
            fw.write("\t".join("chrBase","chr","base","strand","coverage","freqC","freqT")+"\n")
            for line in fi:
                lines=line.strip().split("\t")
                coverage=lines[3]+lines[4]
                if (lines[5] != "CG" or coverage <1) :
                    continue
                strand = "F" if  lines[2] == "+" else "R"
                fw.write("\t".join(lines[0]+"."+lines[1],lines[0],lines[0],strand,coverage,str(round(lines[3]*100/coverage,2)),str(round(lines[4]*100/coverage,2)))+"\n")
            fw.close()







if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='auto cloud analysis .')
    parser.add_argument('-i', "--input_dir",action='store',dest='input_dir',
                        help='Methylation_Extractor Result Dir')
    parser.add_argument('-g', "--group",action='store',dest='group',
                        help='group\tsample ')
    parser.add_argument('-c', "--contrast",action='store',dest='contrast',
                        help='control\ttreat ')
    parser.add_argument('-o', "--outdir",action='store',dest='outdir',default = './10_diffTF',
                        help='output dir')
    args = parser.parse_args()
    if not args.input_dir or not args.group  or not args.contrast :
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)

    outdir=os.path.realpath(args.outdir)
    make_dir(outdir)
    groups=defaultdict(dict)
    contrast={}

    with open(args.group,"r") as fi:
        for line in fi:
            lines=line.strip().split("\t")
            groups[lines[0]][lines[1]]=1
    with open(args.contrast,"r") as fi:
        for line in fi:
            compare=line.strip().replace("\t", "_vs_")
            contrast[compare]=1
    
    methykit_prepare(args.input_dir,outdir)

    for compare in contrast:
        control=compare.split("_vs_")[0]
        treat=compare.split("_vs_")[1]
        with open(f'{outdir}/{compare}.infile',"w") as fw:
            for sample in groups[control]:
                fw.write(sample+"\t"+control+"\t"+CX_report[sample]+"\n")
            for sample in groups[treat]:
                fw.write(sample+"\t"+treat+"\t"+CX_report[sample]+"\n")
        os.system(f"bsub -q psnpublic -o {outdir}/{compare}.%J.o -e {outdir}/{compare}.%J.e -n 6 Rscript {scriptDir}/methyKit_analysis.R {compare}.infile {outdir}")
            


