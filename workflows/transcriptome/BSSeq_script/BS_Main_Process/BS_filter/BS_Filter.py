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


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='auto cloud analysis .')
    parser.add_argument('-r', "--raw_fastq",action='store',dest='raw_fastq',
                        help='raw_fastq.txt | 样本名\t文库名\t样本下机路径')
    parser.add_argument('-o', "--outdir",action='store',dest='outdir',default = './01_RawData',
                        help='output dir')
    args = parser.parse_args()
    if not args.raw_fastq :
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)

    outdir=os.path.realpath(args.outdir)
    make_dir(outdir)
    os.system(f"python3 {scriptDir}/Trimmomatic_Filter.py -r {args.raw_fastq} -o {outdir}/")
    os.system(f"sh {scriptDir}/fastq_stat.sh {outdir}/")
    
